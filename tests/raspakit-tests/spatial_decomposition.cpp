#include <gtest/gtest.h>

import std;
import spatial_decomposition_device_polymer_topology;
import double4;

import ewald_structure_factor;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import intra_molecular_exclusions;
import molecule;
import simd_quatd;
import system;
import simulationbox;
import running_energy;
import energy_status;
import energy_status_inter;
import energy_status_intra;
import interactions_intermolecular;
import interactions_polarization_energy;
import interactions_framework_molecule;
import energy_dudlambda;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import torsion_potential;
import van_der_waals_potential;
import coulomb_potential;
import bond_bond_potential;
import integrators;
import integrators_update;
import integrators_compute;
import thermostat;
import randomnumbers;
import spatial_decomposition_settings;
import spatial_decomposition_cell_list;
import spatial_decomposition_pppm;
import spatial_decomposition_pair_kernel;
import spatial_decomposition_cluster_kernel;
import spatial_decomposition_worker_team;
import spatial_decomposition_force_engine;
import molecular_dynamics_spatial_decomposition;
import molecular_dynamics;
import elastic_constants;
import force_engine;
import spatial_decomposition_device_step;
import spatial_decomposition_device_context;
import spatial_decomposition_device_mesh;
import spatial_decomposition_device_resident;
import thermobarostat;
import minimization_cell_layout;
import mc_moves_hybridmc;
import mc_moves_move_types;
import polymer_links;
import reactive_group;
import polymer_reactions;
import polymerization;

namespace
{
ForceField makeWaterForceField(ForceField::ChargeMethod chargeMethod = ForceField::ChargeMethod::Ewald)
{
  ForceField forceField = ForceField(
      {PseudoAtom("O", false, 15.9996, -0.84760, 0.0, 8, true), PseudoAtom("H", false, 1.0008, 0.42380, 0.0, 1, true)},
      {VDWParameters(78.19743111, 3.16555789), VDWParameters(0.0, 1.0)}, ForceField::MixingRule::Lorentz_Berthelot, 9.0,
      9.0, 9.0, false, false, true);
  forceField.chargeMethod = chargeMethod;
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(14, 14, 14);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 196;
  return forceField;
}

Component makeWater(const ForceField& forceField)
{
  return Component(forceField, "H2O", 304.1282, 7377300.0, 0.22394,
                   {Atom(double3(0.00000, -0.06461, 0.00000), -0.84760, 1.0, 0, 0, 0, false, false),
                    Atom(double3(0.81649, 0.51275, 0.00000), 0.42380, 1.0, 0, 1, 0, false, false),
                    Atom(double3(-0.81649, 0.51275, 0.00000), 0.42380, 1.0, 0, 1, 0, false, false)},
                   {}, {}, 5, 21);
}

// Places the molecules of the system on a jittered lattice with random orientations (no overlaps) and gives the
// atoms of a flexible component small random displacements around their component geometry.
void randomizeConfiguration(System& system, RandomNumber& random)
{
  const std::size_t numberOfMolecules = system.moleculeData.size();
  const std::size_t perAxis = static_cast<std::size_t>(std::ceil(std::cbrt(static_cast<double>(numberOfMolecules))));
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  std::size_t index = 0;
  for (std::size_t m = 0; m < numberOfMolecules; ++m)
  {
    const std::size_t ix = index % perAxis;
    const std::size_t iy = (index / perAxis) % perAxis;
    const std::size_t iz = index / (perAxis * perAxis);
    ++index;
    const double3 fractional(
        (static_cast<double>(ix) + 0.5 + 0.3 * (random.uniform() - 0.5)) / static_cast<double>(perAxis),
        (static_cast<double>(iy) + 0.5 + 0.3 * (random.uniform() - 0.5)) / static_cast<double>(perAxis),
        (static_cast<double>(iz) + 0.5 + 0.3 * (random.uniform() - 0.5)) / static_cast<double>(perAxis));
    // an offset so that some molecules straddle the box boundary
    const double3 center = system.simulationBox.cell * (fractional - double3(0.3, 0.2, 0.1));

    Molecule& molecule = system.moleculeData[m];
    const Component& component = system.components[molecule.componentId];
    molecule.centerOfMassPosition = center;
    molecule.orientation = random.randomSimdQuatd();
    const double3x3 rotation = double3x3::buildRotationMatrixInverse(molecule.orientation);
    for (std::size_t k = 0; k < molecule.numberOfAtoms; ++k)
    {
      double3 local = component.atoms[k].position;
      if (!component.rigid)
      {
        local += 0.1 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
      }
      atoms[molecule.atomIndex + k].position = center + rotation * local;
    }
  }
}

RunningEnergy referenceGradients(System& system)
{
  return Integrators::updateGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.spanOfFrameworkAtoms(),
      system.forceField, system.simulationBox, system.components, system.eik_x, system.eik_y, system.eik_z,
      system.eik_xy, system.trialEik, system.fixedFrameworkStoredEik, system.interpolationGrids,
      system.numberOfMoleculesPerComponent, system.framework, system.spanOfFrameworkDynamics(), &system.crossLinks);
}

std::vector<double3> gradientsOf(const System& system)
{
  std::vector<double3> result;
  for (const AtomDynamics& dynamics : system.spanOfMoleculeDynamics()) result.push_back(dynamics.gradient);
  return result;
}

double rmsDifference(const std::vector<double3>& a, const std::vector<double3>& b)
{
  double sum = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) sum += double3::dot(a[i] - b[i], a[i] - b[i]);
  return std::sqrt(sum / static_cast<double>(a.size()));
}

double rmsNorm(const std::vector<double3>& a)
{
  double sum = 0.0;
  for (const double3& g : a) sum += double3::dot(g, g);
  return std::sqrt(sum / static_cast<double>(a.size()));
}

double maxAbsDifference(const double3x3& a, const double3x3& b)
{
  return std::max({std::abs(a.ax - b.ax), std::abs(a.ay - b.ay), std::abs(a.az - b.az), std::abs(a.bx - b.bx),
                   std::abs(a.by - b.by), std::abs(a.bz - b.bz), std::abs(a.cx - b.cx), std::abs(a.cy - b.cy),
                   std::abs(a.cz - b.cz)});
}

double maxAbs(const double3x3& a)
{
  return std::max({std::abs(a.ax), std::abs(a.ay), std::abs(a.az), std::abs(a.bx), std::abs(a.by), std::abs(a.bz),
                   std::abs(a.cx), std::abs(a.cy), std::abs(a.cz)});
}

SpatialDecompositionSettings settingsFor(std::size_t threads, double skin = 1.0, double meshSpacing = 0.5)
{
  SpatialDecompositionSettings settings;
  settings.numberOfThreads = threads;
  settings.verletSkin = skin;
  settings.meshSpacing = meshSpacing;
  settings.interpolationOrder = 5;
  return settings;
}
}  // namespace

TEST(spatial_decomposition, bspline_weights_partition_of_unity)
{
  for (std::size_t order = 3; order <= 7; ++order)
  {
    for (double w : {0.0, 0.1, 0.37, 0.5, 0.83, 0.999})
    {
      std::array<double, 8> weights{}, derivatives{};
      PPPM::bsplineWeights(order, w, std::span<double>(weights.data(), order),
                           std::span<double>(derivatives.data(), order));
      double sumW = 0.0, sumD = 0.0;
      for (std::size_t j = 0; j < order; ++j)
      {
        EXPECT_GE(weights[j], -1e-15);
        sumW += weights[j];
        sumD += derivatives[j];
      }
      EXPECT_NEAR(sumW, 1.0, 1e-12);
      EXPECT_NEAR(sumD, 0.0, 1e-12);

      // derivative by finite differences
      const double h = 1e-6;
      std::array<double, 8> plus{}, minus{}, dummy{};
      if (w > h && w < 1.0 - h)
      {
        PPPM::bsplineWeights(order, w + h, std::span<double>(plus.data(), order),
                             std::span<double>(dummy.data(), order));
        PPPM::bsplineWeights(order, w - h, std::span<double>(minus.data(), order),
                             std::span<double>(dummy.data(), order));
        for (std::size_t j = 0; j < order; ++j)
        {
          EXPECT_NEAR(derivatives[j], (plus[j] - minus[j]) / (2.0 * h), 1e-6);
        }
      }
    }
  }
  EXPECT_EQ(PPPM::nextFFTFriendly(31), 32u);
  EXPECT_EQ(PPPM::nextFFTFriendly(33), 36u);
  EXPECT_EQ(PPPM::nextFFTFriendly(97), 100u);
}

TEST(spatial_decomposition, temporary_framework_mesh_matches_measured_plan)
{
  const SimulationBox box(16.0, 16.0, 16.0);
  const int3 size(16, 16, 16);
  const std::array<Atom, 1> atoms{Atom({8.0, 8.0, 8.0}, 1.0, 1.0, 0, 0, 0, false, false)};
  const auto [energy, strain] = PPPM::fixedContribution(box, 0.36, size, 3, 1.0, atoms, {});
  const auto potential = PPPM::frameworkPotential(box, 0.36, size, 3, 1.0, atoms, {});

  PPPM reference;
  reference.initialize(box, 0.36, 1.0, 3, 1, 1.0);
  const std::array<std::uint32_t, 1> indices{0};
  const double coordinate = 8.0, unit = 1.0;
  reference.spread(0, indices, &coordinate, &coordinate, &coordinate, &unit, &unit);
  EXPECT_NEAR(energy, reference.solve(true), 1.e-12);
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      EXPECT_NEAR(strain[i][j], reference.reciprocalStrainTensor()[i][j], 1.e-12);

  // At an integer anchor the order-three weights are (0, 1/2, 1/2) along each axis.
  double phi = 0.0;
  for (std::size_t i : {6uz, 7uz})
    for (std::size_t j : {6uz, 7uz})
      for (std::size_t k : {6uz, 7uz})
        phi += static_cast<double>(potential[(i * 16 + j) * 16 + k][0]) / 8.0;
  EXPECT_NEAR(0.5 * phi, energy, 1.e-7);
}

TEST(spatial_decomposition, bond_dipole_mesh_derivatives)
{
  for (std::size_t order = 3; order <= 7; ++order)
  {
    SCOPED_TRACE(order);
    PPPM mesh;
    mesh.initialize(SimulationBox(16.0, 16.0, 16.0), 0.36, 1.0, order, 1, 1.0);
    // In mesh coordinates, both stencils cross a face. Check all six derivatives of the same solve.
    std::array<PPPM::Dipole, 2> sites{{{{0.1, 0.65, 1.3}, {0.25, -0.5, 0.65}},
                                       {{15.7, 1.4, 2.75}, {-0.3, 0.45, 0.25}}}};
    auto solve = [&]
    {
      mesh.spread(0, {}, nullptr, nullptr, nullptr, nullptr, nullptr);
      mesh.spreadDipoles(sites);
      return mesh.solve(false);
    };
    solve();
    const auto g = mesh.interpolateDipole(sites[0]);
    const auto difference = [&](double& v)
    {
      const double original = v, h = 1.e-5;
      v = original + h;
      const double plus = solve();
      v = original - h;
      const double minus = solve();
      v = original;
      return (plus - minus) / (2.0 * h);
    };
    for (std::size_t a = 0; a < 3; ++a)
    {
      EXPECT_NEAR(g.position[a], difference(sites[0].position[a]), 1.e-9);
      EXPECT_NEAR(g.moment[a], difference(sites[0].moment[a]), 1.e-9);
    }
  }
}

TEST(spatial_decomposition, ewald_real_space_table_matches_erfc)
{
  const double alpha = 0.265;
  const double cutoff = 12.0;
  EwaldRealSpaceTable table;
  table.build(alpha, cutoff);
  double maximumValueError = 0.0;
  double maximumDerivativeError = 0.0;
  for (std::size_t k = 0; k <= 20000; ++k)
  {
    const double r = 0.3 + (cutoff - 0.3) * static_cast<double>(k) / 20000.0;
    const double rr = r * r;
    double value, derivative, exactValue, exactDerivative;
    table.evaluate(rr, value, derivative);
    table.exact(rr, exactValue, exactDerivative);
    maximumValueError = std::max(maximumValueError, std::abs(value - exactValue) / std::abs(exactValue));
    maximumDerivativeError =
        std::max(maximumDerivativeError, std::abs(derivative - exactDerivative) / std::abs(exactDerivative));
  }
  EXPECT_LT(maximumValueError, 1e-9);
  EXPECT_LT(maximumDerivativeError, 1e-7);
}

TEST(spatial_decomposition, worker_team_runs_phases_and_propagates_exceptions)
{
  WorkerTeam team(4);
  std::vector<std::size_t> counter(4, 0);
  std::atomic<std::size_t> total{0};
  team.run(
      [&](std::size_t thread)
      {
        team.phase([&] { counter[thread] += 1; });
        team.phase([&] { total.fetch_add(counter[thread]); });
      });
  EXPECT_EQ(total.load(), 4u);

  EXPECT_THROW(team.run(
                   [&](std::size_t thread)
                   {
                     team.phase(
                         [&]
                         {
                           if (thread == 2) throw std::runtime_error("boom");
                         });
                     team.phase([&] { counter[thread] += 1; });
                   }),
               std::runtime_error);

  // the team is usable again afterwards
  total = 0;
  team.run([&](std::size_t) { total.fetch_add(1); });
  EXPECT_EQ(total.load(), 4u);

  WorkerTeam single(1);
  std::size_t calls = 0;
  single.run(
      [&](std::size_t thread)
      {
        EXPECT_EQ(thread, 0u);
        single.phase([&] { ++calls; });
        single.phase([&] { ++calls; });
      });
  EXPECT_EQ(calls, 2u);
}

namespace
{
// Checks the per-domain neighbour lists of a cell list against the brute-force pair set of a box: every pair once,
// consistent ghost images and shifts, balanced ownership. Atoms are placed outside the box on purpose (unwrapped
// positions, several box translations in the shifts).
// `ambiguous` receives the number of ambiguous stencil entries (neighbour cells reached through two offsets).
void checkCellListAgainstBruteForce(const SimulationBox& box, std::size_t numberOfAtoms, double cutoff, double skin,
                                    std::size_t& ambiguous)
{
  ambiguous = 0;
  RandomNumber random(12345);
  std::vector<Atom> atoms;
  for (std::size_t i = 0; i < numberOfAtoms; ++i)
  {
    const double3 fractional(random.uniform() * 3.0 - 1.0, random.uniform() * 3.0 - 1.0, random.uniform() * 3.0 - 1.0);
    Atom atom(box.cell * fractional, 0.0, 1.0, static_cast<std::uint32_t>(i / 3), 0, 0, false, false);
    atoms.push_back(atom);
  }

  const double listCutoffSquared = (cutoff + skin) * (cutoff + skin);

  std::set<std::pair<std::uint32_t, std::uint32_t>> bruteForce;
  for (std::uint32_t i = 0; i < atoms.size(); ++i)
  {
    for (std::uint32_t j = i + 1; j < atoms.size(); ++j)
    {
      if (atoms[i].moleculeId == atoms[j].moleculeId) continue;
      double3 dr = box.applyPeriodicBoundaryConditions(atoms[i].position - atoms[j].position);
      if (double3::dot(dr, dr) < listCutoffSquared) bruteForce.insert({i, j});
    }
  }

  for (std::size_t threads : {1uz, 2uz, 4uz, 6uz, 8uz, 12uz})
  {
    CellList cellList;
    cellList.setup(box, cutoff, skin, threads, std::nullopt);
    cellList.bin(box, atoms);
    for (std::size_t d = 0; d < threads; ++d) cellList.buildLists(d, box);
    ambiguous = 0;
    for (const CellList::StencilEntry& entry : cellList.stencilList) ambiguous += entry.ambiguous;

    // every pair of the system is stored exactly once, as an owned neighbour or as a ghost image whose periodic
    // shift places it within the list cutoff of the owned atom (no minimum-image operation in the kernel)
    std::set<std::pair<std::uint32_t, std::uint32_t>> all;
    std::size_t imagePairs = 0;
    std::size_t smallest = std::numeric_limits<std::size_t>::max();
    std::size_t largest = 0;
    for (std::size_t d = 0; d < threads; ++d)
    {
      const CellList::DomainLists& domain = cellList.domains[d];
      const std::size_t owned = domain.ownedAtoms.size();
      smallest = std::min(smallest, owned);
      largest = std::max(largest, owned);
      ASSERT_EQ(domain.neighbourStart.size(), owned + 1);
      ASSERT_EQ(domain.imageAtom.size(), domain.imageOwner.size());
      ASSERT_EQ(domain.imageAtom.size(), domain.imageShift.size());
      ASSERT_EQ(domain.positions.size(), domain.numberOfLocalAtoms());
      for (std::size_t k = 0; k < owned; ++k)
      {
        const std::uint32_t sortedI = domain.ownedAtoms[k];
        const std::uint32_t i = cellList.sortedToOriginal[sortedI];
        EXPECT_EQ(cellList.ownerOfAtom[sortedI], d);
        // the local positions are the positions less the integer box translation of the build
        const double3 ri = atoms[i].position - CellList::shiftVector(box, cellList.wrap[sortedI]);
        EXPECT_NEAR(domain.positions[k].x, ri.x, 1e-12 * std::max(1.0, std::abs(ri.x)));
        for (std::uint32_t n = domain.neighbourStart[k]; n < domain.neighbourStart[k + 1]; ++n)
        {
          const std::uint32_t local = domain.neighbourList[n];
          ASSERT_LT(local, domain.numberOfLocalAtoms());
          std::uint32_t sortedJ;
          double3 rj;
          if (local < owned)
          {
            sortedJ = domain.ownedAtoms[local];
            rj =
                atoms[cellList.sortedToOriginal[sortedJ]].position - CellList::shiftVector(box, cellList.wrap[sortedJ]);
          }
          else
          {
            const std::uint32_t slot = local - static_cast<std::uint32_t>(owned);
            sortedJ = domain.imageAtom[slot];
            EXPECT_EQ(domain.imageOwner[slot], cellList.ownerOfAtom[sortedJ]);
            rj = atoms[cellList.sortedToOriginal[sortedJ]].position -
                 CellList::shiftVector(box, cellList.wrap[sortedJ]) +
                 CellList::shiftVector(box, domain.imageShift[slot]);
            ++imagePairs;
          }
          // the gathered image position is the shifted position, and it is the interacting image
          const double3 gathered(domain.positions[local].x, domain.positions[local].y, domain.positions[local].z);
          EXPECT_LT((gathered - rj).length(), 1e-9);
          const double3 dr = ri - rj;
          EXPECT_LT(double3::dot(dr, dr), listCutoffSquared);
          const std::uint32_t j = cellList.sortedToOriginal[sortedJ];
          EXPECT_NE(i, j);
          const auto pair = std::make_pair(std::min(i, j), std::max(i, j));
          EXPECT_TRUE(all.insert(pair).second) << "pair stored twice";
        }
      }
      // the reduction table lists every image slot exactly once, under its owner
      std::size_t listedSlots = 0;
      ASSERT_EQ(domain.imagesByOwner.size(), threads);
      for (std::size_t owner = 0; owner < threads; ++owner)
      {
        for (const std::uint32_t slot : domain.imagesByOwner[owner])
        {
          EXPECT_EQ(domain.imageOwner[slot], owner);
          ++listedSlots;
        }
      }
      EXPECT_EQ(listedSlots, domain.imageAtom.size());
    }
    if (threads > 1) EXPECT_GT(imagePairs, 0u);
    EXPECT_EQ(cellList.totalPairs(), bruteForce.size());
    EXPECT_EQ(all, bruteForce) << "threads " << threads;
    // the sub-domain cuts balance the atom count
    EXPECT_LE(largest - smallest, 4u) << "threads " << threads;
  }
}
}  // namespace

// The cell index (cz ny + cy) nx + cx is formed in 32-bit arithmetic, on the host and in the device sort key: the
// grid holds at most 1024 cells per axis, whatever the box and the cutoff.
TEST(spatial_decomposition, cell_grid_is_capped_per_axis)
{
  CellList cells;
  cells.setup(SimulationBox(40.0, 40.0, 40.0), 10.0, 1.0, 1, int3(1, 1, 1));
  const int3 huge = cells.cellGridFor(SimulationBox(100000.0, 50000.0, 20000.0), 3);
  EXPECT_LE(huge.x, 1024);
  EXPECT_LE(huge.y, 1024);
  EXPECT_LE(huge.z, 1024);
  // and in all: the offsets into the stencil (171 entries per cell) are 32-bit as well, which 1024^3 cells pass
  EXPECT_LE(static_cast<std::int64_t>(huge.x) * huge.y * huge.z, std::int64_t{1} << 24);
  EXPECT_GT(static_cast<std::int64_t>(huge.x) * huge.y * huge.z, std::int64_t{1} << 23);
  // a flat box keeps its resolution along the long axes
  const int3 flat = cells.cellGridFor(SimulationBox(100000.0, 50000.0, 40.0), 3);
  EXPECT_EQ(flat.x, 1024);
  EXPECT_EQ(flat.y, 1024);
  EXPECT_EQ(flat.z, 10);
  const int3 small = cells.cellGridFor(SimulationBox(40.0, 40.0, 40.0), 1);
  EXPECT_EQ(small.x, 3);
}

// A box held at the 1024-cell cap along an axis has cells narrower than a third of the list cutoff, and a
// contraction that keeps the count narrows them further: the stencil has to reach farther. The grid update returned
// when the count was unchanged and kept the old stencil, losing the pairs beyond its reach.
TEST(spatial_decomposition, contracted_box_at_the_cell_cap_widens_the_stencil)
{
  CellList cells;
  cells.setup(SimulationBox(4000.0, 30.0, 30.0), 4.0, 1.0, 1, int3(1, 1, 1));
  ASSERT_EQ(cells.numberOfCells.x, 1024);
  EXPECT_EQ(cells.stencilRange.x, 2);  // cells of 3.9 A for a list cutoff of 5 A

  const SimulationBox contracted(1750.0, 30.0, 30.0);
  ASSERT_EQ(cells.cellGridFor(contracted).x, 1024);
  cells.updateCellGrid(contracted);
  EXPECT_EQ(cells.stencilRange.x, 3);  // cells of 1.7 A
}

TEST(spatial_decomposition, cell_list_matches_brute_force_pairs_triclinic)
{
  const SimulationBox box(28.0, 31.0, 26.0, 100.0 * (std::numbers::pi / 180.0), 95.0 * (std::numbers::pi / 180.0),
                          75.0 * (std::numbers::pi / 180.0));
  std::size_t ambiguous = 0;
  checkCellListAgainstBruteForce(box, 1500, 8.0, 1.0, ambiguous);
  EXPECT_EQ(ambiguous, 0u);
}

TEST(spatial_decomposition, cell_list_displacement_check_follows_the_box_not_the_unwrapped_origin)
{
  // a pair 3 A apart, ten boxes from the origin: a 1% barostat scale moves the unwrapped coordinates by ~2 A
  // (more than skin/2) while the pair and the comoving positions are unchanged
  const SimulationBox box(20.0, 20.0, 20.0);
  const double cutoff = 8.0;
  const double skin = 2.0;
  std::vector<Atom> atoms{Atom(double3(200.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(203.0, 1.0, 1.0), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, cutoff, skin, 1, std::nullopt);
  cellList.bin(box, atoms);

  const double scale = 0.99;
  const SimulationBox scaled(20.0 * scale, 20.0 * scale, 20.0 * scale);
  for (Atom& atom : atoms) atom.position = scale * atom.position;
  EXPECT_GT((atoms[0].position - double3(200.0, 1.0, 1.0)).length(), 0.5 * skin);
  EXPECT_FALSE(cellList.refreshPositionsAndCheck(0, atoms, scaled));
}

// A shear can shorten a pair while no perpendicular width of the box shrinks: straightening a tilted cell increases
// the width, yet moves pairs along the diagonal closer by about 12% here, more than the skin of a 10 A list.
// The device compacts its lane lists (cutoff + prune skin) when an atom moved half the skin; a contraction of the box
// since the last compaction spends part of that skin.
TEST(spatial_decomposition, device_compaction_criterion_follows_the_deformation_of_the_box)
{
  const double inner = 8.3;
  const double skin = 0.3;
  EXPECT_FALSE(DeviceStep::pruneSkinExhausted(skin, inner, 0.0, 0.14 * 0.14));
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(skin, inner, 0.0, 0.16 * 0.16));
  // 1% contraction takes 0.083 A: half of what is left is 0.1085 A
  EXPECT_FALSE(DeviceStep::pruneSkinExhausted(skin, inner, 0.01, 0.10 * 0.10));
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(skin, inner, 0.01, 0.12 * 0.12));
  // the whole skin is spent, however little the atoms moved
  EXPECT_TRUE(DeviceStep::pruneSkinExhausted(skin, inner, 0.05, 0.0));

  const SimulationBox box(30.0, 30.0, 30.0);
  EXPECT_NEAR(CellList::largestShortening(SimulationBox(27.0, 27.0, 27.0).cell, box.inverseCell), 0.1, 1e-10);
  EXPECT_DOUBLE_EQ(CellList::largestShortening(SimulationBox(33.0, 33.0, 33.0).cell, box.inverseCell), 0.0);
  EXPECT_NEAR(CellList::largestShortening(box.cell, box.inverseCell), 0.0, 1e-12);
}

TEST(spatial_decomposition, cell_list_displacement_check_rebuilds_when_a_shear_shortens_the_list_cutoff)
{
  const SimulationBox tilted(double3x3(double3(30.0, 0.0, 0.0), double3(7.5, 30.0, 0.0), double3(0.0, 0.0, 30.0)));
  const SimulationBox straight(double3x3(double3(30.0, 0.0, 0.0), double3(0.0, 30.0, 0.0), double3(0.0, 0.0, 30.0)));
  const double3 widthsBefore = tilted.perpendicularWidths();
  const double3 widthsAfter = straight.perpendicularWidths();
  ASSERT_GE(widthsAfter.x, widthsBefore.x);
  ASSERT_GE(widthsAfter.y, widthsBefore.y);
  ASSERT_GE(widthsAfter.z, widthsBefore.z);

  std::vector<Atom> atoms{Atom(double3(0.2, 0.2, 0.2), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(0.6, 0.2, 0.2), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(tilted, 9.0, 1.0, 1, std::nullopt);
  cellList.bin(tilted, atoms);
  EXPECT_DOUBLE_EQ(cellList.skinBudget(tilted), 1.0);
  EXPECT_LT(cellList.skinBudget(straight), 1.0);
  EXPECT_TRUE(cellList.refreshPositionsAndCheck(0, atoms, straight));
}

// The budget of the isotropic contraction is the one the resident (device) integrator compares its displacement with.
TEST(spatial_decomposition, cell_list_skin_budget_follows_an_isotropic_contraction)
{
  const SimulationBox box(30.0, 30.0, 30.0);
  std::vector<Atom> atoms{Atom(double3(0.2, 0.2, 0.2), 0.0, 1.0, 0, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, 9.0, 1.0, 1, std::nullopt);
  cellList.bin(box, atoms);
  EXPECT_NEAR(cellList.skinBudget(SimulationBox(27.0, 27.0, 27.0)), 1.0 - 10.0 * 0.1, 1e-10);
  EXPECT_DOUBLE_EQ(cellList.skinBudget(SimulationBox(33.0, 33.0, 33.0)), 1.0);
}

TEST(spatial_decomposition, cell_list_displacement_check_rebuilds_when_the_box_contracts_the_list_cutoff)
{
  // atoms sit at the origin, so their unwrapped Cartesian displacement under a 30% contraction is a fraction
  // of an Angstrom; a pair at the list cutoff (including a ghost image) shrinks by 3 A, more than the skin
  const SimulationBox box(20.0, 20.0, 20.0);
  const double cutoff = 8.0;
  const double skin = 2.0;
  std::vector<Atom> atoms{Atom(double3(0.4, 0.4, 0.4), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(1.2, 0.4, 0.4), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, cutoff, skin, 1, std::nullopt);
  cellList.bin(box, atoms);

  const double scale = 0.70;
  const SimulationBox scaled(14.0, 14.0, 14.0);
  for (Atom& atom : atoms) atom.position = scale * atom.position;
  EXPECT_LT((atoms[0].position - double3(0.4, 0.4, 0.4)).length(), 0.5 * skin);
  EXPECT_LT((atoms[1].position - double3(1.2, 0.4, 0.4)).length(), 0.5 * skin);
  EXPECT_TRUE(cellList.refreshPositionsAndCheck(0, atoms, scaled));
}

TEST(spatial_decomposition, cell_list_local_positions_are_wrapped_however_far_an_atom_diffused)
{
  // two atoms a few Angstroms apart in the wrapped box, one of them 200 boxes from the origin. The local positions
  // drop the integer translation of the build, so the pair is between two owned atoms 3 Angstrom apart and needs no
  // ghost: with the unwrapped positions it was a ghost shifted by 200 boxes, a local position 4000 Angstrom from the
  // other (single-precision cluster positions about the domain mean lost their digits), and one ghost slot for
  // every distinct wrap count of the atoms that saw it.
  const SimulationBox box(20.0, 20.0, 20.0);
  std::vector<Atom> atoms{Atom(double3(1.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(4001.0, 4.0, 1.0), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, 8.0, 2.0, 1, std::nullopt);
  cellList.bin(box, atoms);
  cellList.buildLists(0, box);

  ASSERT_EQ(cellList.wrap[cellList.originalToSorted[0]], int3(0, 0, 0));
  ASSERT_EQ(cellList.wrap[cellList.originalToSorted[1]], int3(200, 0, 0));

  const CellList::DomainLists& domain = cellList.domains[0];
  EXPECT_EQ(domain.imageAtom.size(), 0u);
  ASSERT_EQ(domain.ownedAtoms.size(), 2u);
  ASSERT_EQ(domain.neighbourList.size(), 1u);
  for (std::size_t k = 0; k < 2; ++k)
  {
    EXPECT_LT(std::abs(domain.positions[k].x), 20.0);
  }
  const double3 a(domain.positions[0].x, domain.positions[0].y, domain.positions[0].z);
  const double3 b(domain.positions[1].x, domain.positions[1].y, domain.positions[1].z);
  EXPECT_NEAR((a - b).length(), 3.0, 1e-9);
}

TEST(spatial_decomposition, cell_list_displacement_check_still_sees_thermal_motion)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  std::vector<Atom> atoms{Atom(double3(1.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(4.0, 1.0, 1.0), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, 8.0, 2.0, 1, std::nullopt);
  cellList.bin(box, atoms);
  atoms[0].position.x += 1.1;
  EXPECT_TRUE(cellList.refreshPositionsAndCheck(0, atoms, box));
  atoms[0].position.x -= 1.1;
  atoms[0].position.x += 0.2;
  EXPECT_FALSE(cellList.refreshPositionsAndCheck(0, atoms, box));
}

// A position that is no number has no displacement to compare: it was lost in the maximum of the check, which
// then kept the lists, and the pair loops skipped the atom without a word. The check asks for the rebuild, whose
// binning names the atom and stops the run.
TEST(spatial_decomposition, cell_list_displacement_check_sees_a_position_that_is_not_finite)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  // (from their bits: this file is compiled like the kits, with a compiler that holds every value to be finite)
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  for (const double broken : {notANumber, infinite})
  {
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      std::vector<Atom> atoms{Atom(double3(1.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                              Atom(double3(4.0, 1.0, 1.0), 0.0, 1.0, 1, 0, 0, false, false)};
      CellList cellList;
      cellList.setup(box, 8.0, 2.0, 1, std::nullopt);
      cellList.bin(box, atoms);
      EXPECT_FALSE(cellList.refreshPositionsAndCheck(0, atoms, box));
      atoms[1].position[axis] = broken;
      EXPECT_TRUE(cellList.refreshPositionsAndCheck(0, atoms, box)) << "axis " << axis;
      EXPECT_THROW(cellList.bin(box, atoms), std::runtime_error) << "axis " << axis;
    }
  }
}

// The same in the prune of the cluster kernel, for a kernel that is used without the check of the cell list.
TEST(spatial_decomposition, cluster_kernel_prune_refuses_a_position_that_is_not_finite)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  std::vector<Atom> atoms{Atom(double3(1.0, 1.0, 1.0), 0.0, 1.0, 0, 0, 0, false, false),
                          Atom(double3(4.0, 1.0, 1.0), 0.0, 1.0, 1, 0, 0, false, false)};
  CellList cellList;
  cellList.setup(box, 8.0, 2.0, 1, std::nullopt);
  cellList.bin(box, atoms);
  cellList.buildLists(0, box);

  const std::vector<LennardJonesPair> pairs{LennardJonesPair{4.0, 1.0 / 9.0, 0.0}};
  ClusterPairKernel<double> kernel;
  kernel.resize(1);
  kernel.setParameters(pairs, 1, false, 8.0, 8.0, 1.0, nullptr, 0.0, 2.0, 1.0);
  ASSERT_TRUE(kernel.pruning());
  kernel.buildLists(0, cellList.domains[0]);
  EXPECT_TRUE(kernel.pruneIfNeeded(0, cellList.domains[0]));   // the first prune
  EXPECT_FALSE(kernel.pruneIfNeeded(0, cellList.domains[0]));  // nothing has moved

  cellList.domains[0].positions[1].y = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  EXPECT_THROW(kernel.pruneIfNeeded(0, cellList.domains[0]), std::runtime_error);
}

TEST(spatial_decomposition, cell_list_matches_brute_force_pairs_small_box)
{
  // cutoff + skin exactly half the box: 6 cells per axis with a 7-wide stencil, so neighbour cells are reached
  // through two offsets (the minimum-image fallback of the cell-pair build)
  const SimulationBox box(18.0, 18.0, 18.0);
  std::size_t ambiguous = 0;
  checkCellListAgainstBruteForce(box, 600, 8.0, 1.0, ambiguous);
  EXPECT_GT(ambiguous, 0u);
}

TEST(spatial_decomposition, engine_matches_exact_ewald_rigid_water)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(7);
  randomizeConfiguration(system, random);

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  const double3x3 referencePressure = system.computeMolecularPressure().second;

  SpatialDecompositionForceEngine engine(settingsFor(1));
  engine.initialize(system);
  EXPECT_TRUE(engine.usesFastKernel());  // plain Lennard-Jones + Ewald, fully coupled atoms
  const RunningEnergy energy = engine.computeGradients(system, true);
  const std::vector<double3> engineGradient = gradientsOf(system);

  // real-space terms: the specialised kernel with the tabulated erfc agrees with the exact kernels to rounding
  EXPECT_NEAR(energy.moleculeMoleculeVDW, reference.moleculeMoleculeVDW,
              1e-8 * std::abs(reference.moleculeMoleculeVDW));
  EXPECT_NEAR(energy.moleculeMoleculeCharge, reference.moleculeMoleculeCharge,
              1e-8 * std::abs(reference.moleculeMoleculeCharge));
  EXPECT_NEAR(energy.ewald_self, reference.ewald_self, 1e-10 * std::abs(reference.ewald_self));
  EXPECT_NEAR(energy.ewald_exclusion, reference.ewald_exclusion, 1e-10 * std::abs(reference.ewald_exclusion));

  // the mesh approximates the (converged) direct k-space sum
  EXPECT_NEAR(energy.ewald_fourier, reference.ewald_fourier, 1e-5 * std::abs(reference.ewald_fourier));
  EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()));

  const double rms = rmsNorm(referenceGradient);
  EXPECT_LT(rmsDifference(engineGradient, referenceGradient), 1e-4 * rms);

  const double3x3 enginePressure = engine.molecularPressureTensor();
  EXPECT_LT(maxAbsDifference(enginePressure, referencePressure), 1e-4 * maxAbs(referencePressure));
}

TEST(BondDipoles, HostDirectPolarizationWithEmptyDipolarSpecies)
{
  ForceField ff = makeWaterForceField();
  ff.computePolarization = true;
  ff.omitInterPolarization = false;
  ff.useEwaldGuestPolarization = false;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.5;
  auto water = makeWater(ff);
  auto absent = water;
  absent.name = "empty";
  absent.bondDipoles = {{0, 1, 0.37}};
  System system(ff, SimulationBox(25.0, 26.0, 27.0), false, 300.0, 1e5, 1.0, {}, {water, absent}, {}, {64, 0}, 5);
  RandomNumber random(783);
  randomizeConfiguration(system, random);
  const auto reference = system.computeTotalEnergies();
  ASSERT_LT(reference.polarization, -1.e-6);
  auto settings = settingsFor(2, 1.0, 0.6);
  ForceEngine engine(settings);
  const auto energy = engine.computeGradients(system, true);
  EXPECT_NEAR(energy.polarization, reference.polarization, 1.e-8);
  settings.interpolationOrder = 3;
  ForceEngine lowOrder(settings);
  EXPECT_THROW(lowOrder.initialize(system), std::runtime_error);
}

TEST(spatial_decomposition, fixed_charge_direct_polarization_requires_continuous_mesh_forces)
{
  auto ff = makeWaterForceField();
  ff.computePolarization = true;
  ff.omitInterPolarization = true;
  ff.useEwaldGuestPolarization = false;
  ff.pseudoAtoms[0].polarizability = 0.6;
  const SimulationBox box(25.0, 26.0, 27.0);
  const std::vector<Atom> unit = {Atom({0.96, 0.31, 0.5}, 0.37, 1.0, 0, 0, 0, false, true),
                                  Atom({0.04, 0.31, 0.5}, -0.37, 1.0, 0, 1, 0, false, true)};
  Framework host(ff, "fixed", box, 1, unit, unit, {1, 1, 1});
  System s(ff, std::nullopt, false, 300.0, 1e5, 1.0, {host}, {makeWater(ff)}, {}, {2}, 5);
  ASSERT_FALSE(s.hasBondDipoles());
  ASSERT_FALSE(s.usesLivePolarization());
  auto settings = settingsFor(1, 1.0, 0.6);
  settings.interpolationOrder = 3;
  ForceEngine lowOrder(settings);
  EXPECT_THROW(lowOrder.validateLayout(s), std::runtime_error);
  EXPECT_THROW(lowOrder.initialize(s), std::runtime_error);
  settings.interpolationOrder = 4;
  ForceEngine continuous(settings);
  EXPECT_NO_THROW(continuous.validateLayout(s));

  // The restriction does not apply to ordinary bulk charge interpolation.
  ff.computePolarization = false;
  System bulk(ff, box, false, 300.0, 1e5, 1.0, {}, {makeWater(ff)}, {}, {2}, 5);
  EXPECT_NO_THROW(lowOrder.validateLayout(bulk));
}

TEST(spatial_decomposition, restart_keeps_stage_mesh_and_uses_current_cell_for_bond_dipoles)
{
  ForceField ff = makeWaterForceField();
  Component water = makeWater(ff);
  water.bondDipoles = {{0, 1, 0.37}, {0, 2, -0.21}};
  const SimulationBox initial(25.0, 26.0, 27.0);
  System system(ff, initial, false, 300.0, 1e5, 1.0, {}, {water}, {}, {64}, 5);
  RandomNumber random(783);
  randomizeConfiguration(system, random);
  const auto settings = settingsFor(1, 1.0, 0.75);
  ForceEngine original(settings);
  original.initialize(system);
  original.computeGradients(system, true);

  // The new cell would select a different FFT grid if used for mesh selection on restart.
  system.simulationBox = SimulationBox(30.0, 31.0, 32.0, 1.48, 1.55, 1.59);
  const auto reference = original.computeGradients(system, true);
  const auto gradients = gradientsOf(system);
  const auto pressure = original.molecularPressureTensor();
  ForceEngine resumed(settings);
  resumed.initialize(system, &initial);
  const auto energy = resumed.computeGradients(system, true);
  EXPECT_NEAR(energy.ewald_fourier, reference.ewald_fourier, 1e-12 * std::abs(reference.ewald_fourier));
  EXPECT_LT(rmsDifference(gradientsOf(system), gradients), 1e-12 * rmsNorm(gradients));
  EXPECT_LT(maxAbsDifference(resumed.molecularPressureTensor(), pressure), 1e-12 * maxAbs(pressure));
}

TEST(spatial_decomposition, force_engine_is_a_movable_value)
{
  static_assert(std::is_nothrow_move_constructible_v<ForceEngine> && std::is_nothrow_move_assignable_v<ForceEngine>);
  static_assert(!std::is_copy_constructible_v<ForceEngine>);

  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(7);
  randomizeConfiguration(system, random);

  // an initialized engine (worker threads, FFTW plans and meshes, cell list) is moved into a vector that
  // reallocates, as the driver's std::vector<ForceEngine> does; the moved engine must give the same results
  ForceEngine original(settingsFor(4));
  original.initialize(system);
  const RunningEnergy before = original.computeGradients(system, true);
  const std::vector<double3> gradientBefore = gradientsOf(system);
  const double3x3 pressureBefore = original.molecularPressureTensor();

  std::vector<ForceEngine> engines;
  engines.push_back(std::move(original));
  engines.emplace_back(settingsFor(1));  // reallocation moves the first engine again
  ForceEngine& moved = engines.front();
  EXPECT_TRUE(moved.initialized());
  EXPECT_EQ(moved.numberOfThreads(), 4uz);

  const RunningEnergy after = moved.computeGradients(system, true);
  EXPECT_EQ(after.potentialEnergy(), before.potentialEnergy());
  EXPECT_EQ(after.ewald_fourier, before.ewald_fourier);
  EXPECT_LT(rmsDifference(gradientsOf(system), gradientBefore), 1e-12 * rmsNorm(gradientBefore));
  EXPECT_LT(maxAbsDifference(moved.molecularPressureTensor(), pressureBefore), 1e-12 * maxAbs(pressureBefore));
  EXPECT_EQ(moved.timings().steps, 2uz);

  ForceEngine assigned(settingsFor(1));
  assigned = std::move(engines.front());
  EXPECT_EQ(assigned.computeGradients(system, true).potentialEnergy(), before.potentialEnergy());
}

TEST(spatial_decomposition, engine_threads_agree_with_serial_rigid_water)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(11);
  randomizeConfiguration(system, random);

  SpatialDecompositionForceEngine serial(settingsFor(1));
  serial.initialize(system);
  const RunningEnergy serialEnergy = serial.computeGradients(system, true);
  const std::vector<double3> serialGradient = gradientsOf(system);
  const double3x3 serialPressure = serial.molecularPressureTensor();
  const double rms = rmsNorm(serialGradient);

  std::vector<double3> originalPositions;
  for (const Atom& atom : system.spanOfMoleculeAtoms()) originalPositions.push_back(atom.position);

  for (std::size_t threads : {2uz, 3uz, 4uz, 8uz})
  {
    {
      std::span<Atom> atoms = system.spanOfMoleculeAtoms();
      for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].position = originalPositions[i];
    }
    SpatialDecompositionForceEngine parallel(settingsFor(threads));
    parallel.initialize(system);
    const RunningEnergy energy = parallel.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    EXPECT_NEAR(energy.moleculeMoleculeVDW, serialEnergy.moleculeMoleculeVDW,
                1e-9 * std::abs(serialEnergy.moleculeMoleculeVDW));
    EXPECT_NEAR(energy.moleculeMoleculeCharge, serialEnergy.moleculeMoleculeCharge,
                1e-9 * std::abs(serialEnergy.moleculeMoleculeCharge));
    EXPECT_NEAR(energy.ewald_fourier, serialEnergy.ewald_fourier, 1e-9 * std::abs(serialEnergy.ewald_fourier));
    EXPECT_NEAR(energy.ewald_exclusion, serialEnergy.ewald_exclusion, 1e-10 * std::abs(serialEnergy.ewald_exclusion));
    EXPECT_NEAR(energy.potentialEnergy(), serialEnergy.potentialEnergy(),
                1e-9 * std::abs(serialEnergy.potentialEnergy()));
    EXPECT_LT(rmsDifference(gradient, serialGradient), 1e-9 * rms) << "threads " << threads;
    EXPECT_LT(maxAbsDifference(parallel.molecularPressureTensor(), serialPressure), 1e-9 * maxAbs(serialPressure));

    // a second evaluation after small displacements reuses the lists (no rebuild) and must still agree
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (Atom& atom : atoms)
    {
      atom.position += 0.05 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
    }
    const RunningEnergy movedParallel = parallel.computeGradients(system, false);
    const std::vector<double3> movedGradient = gradientsOf(system);
    const RunningEnergy movedSerial = serial.computeGradients(system, false);
    const std::vector<double3> movedSerialGradient = gradientsOf(system);
    EXPECT_NEAR(movedParallel.potentialEnergy(), movedSerial.potentialEnergy(),
                1e-9 * std::abs(movedSerial.potentialEnergy()));
    EXPECT_LT(rmsDifference(movedGradient, movedSerialGradient), 1e-9 * rmsNorm(movedSerialGradient));
    EXPECT_GT(parallel.timings().steps, parallel.timings().rebuilds);
  }
}

namespace
{
struct KernelTolerances
{
  double vdw;       ///< relative, molecule-molecule Lennard-Jones energy
  double charge;    ///< relative, real-space Coulomb energy
  double total;     ///< relative, potential energy
  double gradient;  ///< relative rms
  double pressure;  ///< relative max-abs
  /// relative, Ewald Fourier energy and self + exclusion correction (1e-10 unless the mesh / the molecular terms
  /// are evaluated on the device)
  double fourier{1e-10};
  double correction{1e-10};
};

/// Compares the engine with \p candidate settings against the engine with the default (scalar double) kernel on
/// a water box, at 1 and 4 threads, including a second evaluation after small displacements (lists reused).
void expectKernelAgreesWithScalar(const SpatialDecompositionSettings& candidate, const KernelTolerances& tolerance)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(13);
  randomizeConfiguration(system, random);

  std::vector<double3> originalPositions;
  for (const Atom& atom : system.spanOfMoleculeAtoms()) originalPositions.push_back(atom.position);

  for (std::size_t threads : {1uz, 4uz})
  {
    {
      std::span<Atom> atoms = system.spanOfMoleculeAtoms();
      for (std::size_t i = 0; i < atoms.size(); ++i) atoms[i].position = originalPositions[i];
    }
    SpatialDecompositionForceEngine reference(settingsFor(threads));
    reference.initialize(system);
    EXPECT_TRUE(reference.usesFastKernel());
    const RunningEnergy referenceEnergy = reference.computeGradients(system, true);
    const std::vector<double3> referenceGradient = gradientsOf(system);
    const double3x3 referencePressure = reference.molecularPressureTensor();
    const double rms = rmsNorm(referenceGradient);

    SpatialDecompositionSettings settings = candidate;
    settings.numberOfThreads = threads;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    EXPECT_TRUE(engine.usesFastKernel());
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);

    EXPECT_NEAR(energy.moleculeMoleculeVDW, referenceEnergy.moleculeMoleculeVDW,
                tolerance.vdw * std::abs(referenceEnergy.moleculeMoleculeVDW))
        << "threads " << threads;
    EXPECT_NEAR(energy.moleculeMoleculeCharge, referenceEnergy.moleculeMoleculeCharge,
                tolerance.charge * std::abs(referenceEnergy.moleculeMoleculeCharge))
        << "threads " << threads;
    // the mesh, self and exclusion terms are evaluated in double by the same code in both engines, unless on the
    // device (the self and exclusion energies cancel strongly: their sum is compared)
    EXPECT_NEAR(energy.ewald_fourier, referenceEnergy.ewald_fourier,
                tolerance.fourier * std::abs(referenceEnergy.ewald_fourier))
        << "threads " << threads;
    EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion,
                referenceEnergy.ewald_self + referenceEnergy.ewald_exclusion,
                tolerance.correction * std::abs(referenceEnergy.ewald_self + referenceEnergy.ewald_exclusion))
        << "threads " << threads;
    EXPECT_NEAR(energy.potentialEnergy(), referenceEnergy.potentialEnergy(),
                tolerance.total * std::abs(referenceEnergy.potentialEnergy()))
        << "threads " << threads;
    EXPECT_LT(rmsDifference(gradient, referenceGradient), tolerance.gradient * rms) << "threads " << threads;
    EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), referencePressure),
              tolerance.pressure * maxAbs(referencePressure))
        << "threads " << threads;

    // after small displacements (lists reused, positions refreshed relative to the sub-domain origin)
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (Atom& atom : atoms)
    {
      atom.position += 0.05 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
    }
    const RunningEnergy movedEngine = engine.computeGradients(system, false);
    const std::vector<double3> movedGradient = gradientsOf(system);
    const RunningEnergy movedReference = reference.computeGradients(system, false);
    const std::vector<double3> movedReferenceGradient = gradientsOf(system);
    EXPECT_NEAR(movedEngine.potentialEnergy(), movedReference.potentialEnergy(),
                tolerance.total * std::abs(movedReference.potentialEnergy()))
        << "threads " << threads;
    EXPECT_LT(rmsDifference(movedGradient, movedReferenceGradient),
              tolerance.gradient * rmsNorm(movedReferenceGradient))
        << "threads " << threads;
    EXPECT_GT(engine.timings().steps, engine.timings().rebuilds);

    // larger displacements: beyond half the prune skin (the pruned list is rebuilt from the Verlet list) but
    // within half the Verlet skin (no rebuild)
    for (Atom& atom : atoms)
    {
      atom.position += 0.4 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
    }
    const RunningEnergy prunedEngine = engine.computeGradients(system, false);
    const std::vector<double3> prunedGradient = gradientsOf(system);
    const RunningEnergy prunedReference = reference.computeGradients(system, false);
    const std::vector<double3> prunedReferenceGradient = gradientsOf(system);
    EXPECT_NEAR(prunedEngine.potentialEnergy(), prunedReference.potentialEnergy(),
                tolerance.total * std::abs(prunedReference.potentialEnergy()))
        << "threads " << threads;
    EXPECT_LT(rmsDifference(prunedGradient, prunedReferenceGradient),
              tolerance.gradient * rmsNorm(prunedReferenceGradient))
        << "threads " << threads;
    EXPECT_EQ(engine.timings().rebuilds, 1uz);
  }
}

// A barostat re-derives the automatic cutoffs after every cell change; the kernels prepared with the old cutoffs
// (the specialised cluster kernels and the device hold them as parameters) must follow. The Lennard-Jones cutoff is
// lowered from 9 to 7 A on an engine that has already evaluated the system, with and without charges (with charges
// the Coulomb cutoff and the Ewald alpha stay, so the Ewald table alone does not signal the change), and compared
// with an engine prepared at 7 A from the start.
void expectKernelFollowsACutoffChange(const SpatialDecompositionSettings& settings, bool withCharge,
                                      double tolerance)
{
  ForceField forceField = makeWaterForceField();
  forceField.useCharge = withCharge;
  Component water = makeWater(forceField);
  const auto makeSystem = [&]()
  {
    System system =
        System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
    RandomNumber random(13);
    randomizeConfiguration(system, random);
    return system;
  };

  System system = makeSystem();
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  ASSERT_TRUE(engine.usesFastKernel());
  const RunningEnergy before = engine.computeGradients(system, true);

  system.forceField.cutOffMoleculeVDW = 7.0;
  const RunningEnergy changed = engine.computeGradients(system, true);
  const std::vector<double3> changedGradient = gradientsOf(system);
  const double3x3 changedPressure = engine.molecularPressureTensor();

  System reference = makeSystem();
  reference.forceField.cutOffMoleculeVDW = 7.0;
  SpatialDecompositionForceEngine fresh(settings);
  fresh.initialize(reference);
  ASSERT_TRUE(fresh.usesFastKernel());
  const RunningEnergy expected = fresh.computeGradients(reference, true);
  const std::vector<double3> expectedGradient = gradientsOf(reference);

  // the shorter cutoff changes the Lennard-Jones energy by far more than the tolerance
  EXPECT_GT(std::abs(expected.moleculeMoleculeVDW - before.moleculeMoleculeVDW),
            1e-3 * std::abs(expected.moleculeMoleculeVDW));
  EXPECT_NEAR(changed.moleculeMoleculeVDW, expected.moleculeMoleculeVDW,
              tolerance * std::abs(expected.moleculeMoleculeVDW));
  EXPECT_NEAR(changed.moleculeMoleculeCharge, expected.moleculeMoleculeCharge,
              tolerance * std::max(1.0, std::abs(expected.moleculeMoleculeCharge)));
  EXPECT_NEAR(changed.potentialEnergy(), expected.potentialEnergy(), tolerance * std::abs(expected.potentialEnergy()));
  EXPECT_LT(rmsDifference(changedGradient, expectedGradient), tolerance * rmsNorm(expectedGradient));
  EXPECT_LT(maxAbsDifference(changedPressure, fresh.molecularPressureTensor()),
            tolerance * maxAbs(fresh.molecularPressureTensor()));
}
}  // namespace

TEST(spatial_decomposition, engine_validate_layout_does_not_prepare_the_kernels)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {8}, 5);
  SpatialDecompositionForceEngine engine(settingsFor(1));
  engine.validateLayout(system);
  EXPECT_FALSE(engine.initialized());

  System tight(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {1}, 5);
  SpatialDecompositionSettings wideSkin = settingsFor(1, 6.0);
  SpatialDecompositionForceEngine probe(wideSkin);
  EXPECT_THROW(probe.validateLayout(tight), std::runtime_error);
}

// MC initialization can insert into a component that had no molecules when the engine was first prepared.
// The specialised kernels decide their switching from the types that are present: an empty configuration
// used to leave the kernels in truncated mode. The engine must follow the inserted atoms.
TEST(spatial_decomposition, engine_follows_molecules_inserted_after_initialize)
{
  ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}}, {{119.8, 3.405}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  forceField.setTruncationMethod(ForceField::TruncationMethod::Switched, 8.0);
  Component argon = Component(forceField, "Ar", 150.0, 4.8e6, 0.0,
                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);

  System empty(forceField, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e4, 1.0, {}, {argon}, {}, {0}, 5);
  SpatialDecompositionForceEngine engine(settingsFor(2));
  engine.initialize(empty);
  ASSERT_TRUE(engine.usesFastKernel());
  ASSERT_EQ(empty.spanOfMoleculeAtoms().size(), 0uz);

  RandomNumber random(11);
  for (std::size_t ix = 0; ix < 4; ++ix)
    for (std::size_t iy = 0; iy < 4; ++iy)
      for (std::size_t iz = 0; iz < 4; ++iz)
      {
        const double3 position =
            6.5 * double3(static_cast<double>(ix) + 0.5, static_cast<double>(iy) + 0.5, static_cast<double>(iz) + 0.5) +
            1.5 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
        Atom atom = argon.atoms[0];
        atom.position = position;
        empty.insertMolecule(0, Molecule(position, simd_quatd(), argon.totalMass, 0, 1), {atom});
      }
  ASSERT_EQ(empty.spanOfMoleculeAtoms().size(), 64uz);

  const RunningEnergy changed = engine.computeGradients(empty, true);
  const std::vector<double3> changedGradient = gradientsOf(empty);

  SpatialDecompositionForceEngine fresh(settingsFor(2));
  fresh.initialize(empty);
  ASSERT_TRUE(fresh.usesFastKernel());
  const RunningEnergy expected = fresh.computeGradients(empty, true);
  EXPECT_NEAR(changed.moleculeMoleculeVDW, expected.moleculeMoleculeVDW, 1e-10 * std::abs(expected.moleculeMoleculeVDW));
  EXPECT_LT(rmsDifference(changedGradient, gradientsOf(empty)), 1e-10 * rmsNorm(gradientsOf(empty)));

  // the switched cutoff removes a large slice of the truncated energy
  System truncated = empty;
  truncated.forceField.setTruncationMethod(ForceField::TruncationMethod::Truncated);
  SpatialDecompositionForceEngine truncatedEngine(settingsFor(2));
  truncatedEngine.initialize(truncated);
  const RunningEnergy truncatedEnergy = truncatedEngine.computeGradients(truncated, false);
  EXPECT_GT(std::abs(truncatedEnergy.moleculeMoleculeVDW - expected.moleculeMoleculeVDW),
            1e-3 * std::abs(expected.moleculeMoleculeVDW));
}

// A composition change that keeps the atom count (an identity change: one molecule replaced by one of another
// component at the same position) changes types, static sums and the bonded partition without any atom moving. The
// engine must follow it as it follows an insertion: the type copies of its lists and its sums are rebuilt, not kept
// until some displacement happens to force a rebuild.
TEST(spatial_decomposition, engine_follows_an_identity_change_that_keeps_the_atom_count)
{
  ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}, {"Kr", false, 83.798, 0.0, 0.0, 36, false}},
                        {{119.8, 3.405}, {164.0, 3.65}}, ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0,
                        false, false, false);
  forceField.setTruncationMethod(ForceField::TruncationMethod::Switched, 8.0);
  Component argon = Component(forceField, "Ar", 150.0, 4.8e6, 0.0,
                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  Component krypton = Component(forceField, "Kr", 209.0, 5.5e6, 0.0,
                                {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 1, 1, false, false)}, {}, {}, 5, 21);

  System system(forceField, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e4, 1.0, {}, {argon, krypton}, {}, {0, 0},
                5);
  RandomNumber random(11);
  for (std::size_t ix = 0; ix < 4; ++ix)
    for (std::size_t iy = 0; iy < 4; ++iy)
      for (std::size_t iz = 0; iz < 4; ++iz)
      {
        const double3 position =
            6.5 * double3(static_cast<double>(ix) + 0.5, static_cast<double>(iy) + 0.5, static_cast<double>(iz) + 0.5) +
            1.5 * double3(random.uniform() - 0.5, random.uniform() - 0.5, random.uniform() - 0.5);
        Atom atom = argon.atoms[0];
        atom.position = position;
        system.insertMolecule(0, Molecule(position, simd_quatd(), argon.totalMass, 0, 1), {atom});
      }
  SpatialDecompositionForceEngine engine(settingsFor(2));
  engine.initialize(system);
  ASSERT_TRUE(engine.usesFastKernel());
  const RunningEnergy before = engine.computeGradients(system, true);

  // the last argon becomes a krypton in place: the same atom count, the same slot, the same position
  const double3 position = system.spanOfMoleculeAtoms().back().position;
  system.deleteMolecule(0, 63, system.spanOfMolecule(0, 63));
  Atom atom = krypton.atoms[0];
  atom.position = position;
  system.insertMolecule(1, Molecule(position, simd_quatd(), krypton.totalMass, 1, 1), {atom});
  ASSERT_EQ(system.spanOfMoleculeAtoms().size(), 64uz);
  ASSERT_EQ(system.numberOfMoleculesPerComponent[1], 1uz);

  const RunningEnergy changed = engine.computeGradients(system, true);
  const std::vector<double3> changedGradient = gradientsOf(system);

  SpatialDecompositionForceEngine fresh(settingsFor(2));
  fresh.initialize(system);
  const RunningEnergy expected = fresh.computeGradients(system, true);
  EXPECT_GT(std::abs(expected.moleculeMoleculeVDW - before.moleculeMoleculeVDW),
            1e-6 * std::abs(before.moleculeMoleculeVDW));
  EXPECT_NEAR(changed.moleculeMoleculeVDW, expected.moleculeMoleculeVDW,
              1e-10 * std::abs(expected.moleculeMoleculeVDW));
  EXPECT_LT(rmsDifference(changedGradient, gradientsOf(system)), 1e-10 * rmsNorm(gradientsOf(system)));
}

// A polymerization retyping can introduce a type that no component template carried. The pair kernel must
// drop the specialised path when that type is not plain Lennard-Jones of the same truncation.
TEST(spatial_decomposition, engine_reprepares_the_kernel_when_a_new_type_appears)
{
  ForceField forceField({{"Ar", false, 39.948, 0.0, 0.0, 18, false}, {"Xe", false, 131.293, 0.0, 0.0, 54, false}},
                        {{119.8, 3.405}, {164.0, 3.63}}, ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0,
                        false, false, false);
  for (std::size_t a = 0; a < 2; ++a)
  {
    for (std::size_t b = 0; b < 2; ++b)
    {
      if (a == 0 && b == 0) continue;
      VDWParameters& pair = forceField(a, b);
      pair.type = VDWParameters::Type::LennardJonesSwitched;
      pair.computeDerivedParameters(10.0, 300.0, 8.0);
    }
  }
  Component argon = Component(forceField, "Ar", 150.0, 4.8e6, 0.0,
                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21);
  System system(forceField, SimulationBox(26.0, 26.0, 26.0), false, 300.0, 1e4, 1.0, {}, {argon}, {}, {64}, 5);
  RandomNumber random(17);
  randomizeConfiguration(system, random);

  SpatialDecompositionForceEngine engine(settingsFor(2));
  engine.initialize(system);
  ASSERT_TRUE(engine.usesFastKernel());
  const RunningEnergy before = engine.computeGradients(system, false);

  for (Atom& atom : system.spanOfMoleculeAtoms()) atom.type = 1;
  engine.topologyChanged(system);
  const RunningEnergy changed = engine.computeGradients(system, false);

  SpatialDecompositionForceEngine fresh(settingsFor(2));
  fresh.initialize(system);
  const RunningEnergy expected = fresh.computeGradients(system, false);
  EXPECT_NEAR(changed.moleculeMoleculeVDW, expected.moleculeMoleculeVDW, 1e-10 * std::abs(expected.moleculeMoleculeVDW));
  EXPECT_GT(std::abs(expected.moleculeMoleculeVDW - before.moleculeMoleculeVDW),
            1e-3 * std::abs(expected.moleculeMoleculeVDW));
}

TEST(spatial_decomposition, engine_cluster_kernels_follow_a_cutoff_change)
{
  for (const bool withCharge : {false, true})
  {
    SpatialDecompositionSettings mixed = settingsFor(2);
    mixed.pairPrecision = PairPrecision::Mixed;
    expectKernelFollowsACutoffChange(mixed, withCharge, 1e-6);

    SpatialDecompositionSettings cluster = settingsFor(2);
    cluster.clusterKernelForDouble = true;
    expectKernelFollowsACutoffChange(cluster, withCharge, 1e-10);

    expectKernelFollowsACutoffChange(settingsFor(2), withCharge, 1e-10);
  }
}

TEST(spatial_decomposition, engine_cluster_kernel_double_matches_scalar_rigid_water)
{
  // the same arithmetic in a different order: agreement to rounding
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.clusterKernelForDouble = true;
  expectKernelAgreesWithScalar(settings,
                               {.vdw = 1e-10, .charge = 1e-9, .total = 1e-9, .gradient = 1e-9, .pressure = 1e-9});
}

// Two sites of no van der Waals strength (the water hydrogens: epsilon 0) on one point, in different molecules:
// the pair contributes nothing, as in potentialVDW, instead of 0 * (inf - inf) at rr = 0 in the fast kernels.
TEST(spatial_decomposition, engine_fast_kernels_skip_coincident_sites_of_no_strength)
{
  ForceField forceField = makeWaterForceField();
  forceField.useCharge = false;
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(29);
  randomizeConfiguration(system, random);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[4].position = atoms[1].position;  // a hydrogen of molecule 1 on a hydrogen of molecule 0

  SpatialDecompositionSettings scalar = settingsFor(1);
  SpatialDecompositionSettings cluster = settingsFor(1);
  cluster.clusterKernelForDouble = true;
  SpatialDecompositionSettings mixed = settingsFor(1);
  mixed.pairPrecision = PairPrecision::Mixed;
  for (const SpatialDecompositionSettings& settings : {scalar, cluster, mixed})
  {
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    ASSERT_TRUE(engine.usesFastKernel());
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::string vdw = std::to_string(energy.moleculeMoleculeVDW);
    EXPECT_EQ(vdw.find("nan"), std::string::npos) << vdw;
    EXPECT_EQ(vdw.find("inf"), std::string::npos) << vdw;
    const std::string gradient = std::to_string(rmsNorm(gradientsOf(system)));
    EXPECT_EQ(gradient.find("nan"), std::string::npos) << gradient;
    EXPECT_EQ(gradient.find("inf"), std::string::npos) << gradient;
  }
}

// Two interacting atoms on one point: the scalar fast kernel divided by the separation as it is (the general forms
// and the cluster kernels hold it off zero), which gave an energy of infinity - infinity and a force of infinity * 0.
// With and without charges: the tabulated Ewald term below its first node is 1 / r as well.
TEST(spatial_decomposition, engine_fast_kernels_keep_two_interacting_atoms_on_one_point_finite)
{
  for (const bool useCharge : {false, true})
  {
    ForceField forceField = makeWaterForceField();
    forceField.useCharge = useCharge;
    Component water = makeWater(forceField);
    System system =
        System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
    RandomNumber random(29);
    randomizeConfiguration(system, random);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    const std::size_t size = water.atoms.size();
    atoms[size].position = atoms[0].position;  // the oxygen of molecule 1 on the oxygen of molecule 0

    SpatialDecompositionSettings scalar = settingsFor(1);
    SpatialDecompositionSettings cluster = settingsFor(1);
    cluster.clusterKernelForDouble = true;
    for (const SpatialDecompositionSettings& settings : {scalar, cluster})
    {
      const std::string label = std::string(settings.clusterKernelForDouble ? "cluster kernel" : "scalar kernel") +
                                (useCharge ? ", charges" : "");
      SpatialDecompositionForceEngine engine(settings);
      engine.initialize(system);
      ASSERT_TRUE(engine.usesFastKernel());
      const RunningEnergy energy = engine.computeGradients(system, true);
      const std::string vdw = std::to_string(energy.moleculeMoleculeVDW);
      EXPECT_EQ(vdw.find("nan"), std::string::npos) << vdw << " " << label;
      EXPECT_EQ(vdw.find("inf"), std::string::npos) << vdw << " " << label;
      const std::string charge = std::to_string(energy.moleculeMoleculeCharge);
      EXPECT_EQ(charge.find("nan"), std::string::npos) << charge << " " << label;
      EXPECT_EQ(charge.find("inf"), std::string::npos) << charge << " " << label;
      // the overlap is seen: an energy far above every other
      EXPECT_GT(energy.moleculeMoleculeVDW, 1.0e20) << label;
      const std::string gradient = std::to_string(rmsNorm(gradientsOf(system)));
      EXPECT_EQ(gradient.find("nan"), std::string::npos) << gradient << " " << label;
      EXPECT_EQ(gradient.find("inf"), std::string::npos) << gradient << " " << label;
    }
  }
}

TEST(spatial_decomposition, engine_mixed_precision_agrees_with_double_rigid_water)
{
  // Single-precision pair geometry (positions within ~25 Angstrom of the sub-domain origin, so about 2e-6
  // Angstrom) and closed-form erfc (absolute error 1.5e-7), double accumulation. Measured: Lennard-Jones energy
  // 2e-8, real-space Coulomb energy 3e-5 (the erfc error is systematic and the water charges cancel strongly),
  // total energy 3e-6, gradient rms 8e-7, pressure 1.4e-6 relative.
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairPrecision = PairPrecision::Mixed;
  expectKernelAgreesWithScalar(settings,
                               {.vdw = 1e-6, .charge = 1e-4, .total = 1e-5, .gradient = 1e-5, .pressure = 1e-5});
}

// Molecules that diffused hundreds of boxes in opposite directions (unwrapped MD coordinates): the mixed-precision
// cluster kernel takes its single-precision positions about the domain origin from the wrapped positions, so it
// agrees with double as for a configuration in the box. With the unwrapped positions they were 15,000 Angstrom from
// the origin and kept a millionth of an Angstrom of digits less than that.
TEST(spatial_decomposition, engine_mixed_precision_agrees_with_double_after_unwrapped_diffusion)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(13);
  randomizeConfiguration(system, random);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t m = 0; m < system.moleculeData.size(); ++m)
  {
    Molecule& molecule = system.moleculeData[m];
    const double sign = (m % 2 == 0) ? 1.0 : -1.0;
    const double3 translation = system.simulationBox.cell * double3(500.0 * sign, -300.0 * sign, 400.0);
    molecule.centerOfMassPosition += translation;
    for (std::size_t k = 0; k < molecule.numberOfAtoms; ++k) atoms[molecule.atomIndex + k].position += translation;
  }

  SpatialDecompositionForceEngine reference(settingsFor(1));
  reference.initialize(system);
  const RunningEnergy referenceEnergy = reference.computeGradients(system, true);
  const std::vector<double3> referenceGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairPrecision = PairPrecision::Mixed;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  const RunningEnergy energy = engine.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  // the tolerances of engine_mixed_precision_agrees_with_double_rigid_water
  EXPECT_NEAR(energy.moleculeMoleculeVDW, referenceEnergy.moleculeMoleculeVDW,
              1e-6 * std::abs(referenceEnergy.moleculeMoleculeVDW));
  EXPECT_NEAR(energy.moleculeMoleculeCharge, referenceEnergy.moleculeMoleculeCharge,
              1e-4 * std::abs(referenceEnergy.moleculeMoleculeCharge));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-5 * rmsNorm(referenceGradient));
}

/// The device backends: every device test runs on each available one (skipped where the device is missing).
class SpatialDecompositionDevice : public testing::TestWithParam<PairDevice>
{
};
INSTANTIATE_TEST_SUITE_P(spatial_decomposition, SpatialDecompositionDevice,
                         testing::Values(PairDevice::OpenCL, PairDevice::Metal, PairDevice::CUDA),
                         [](const testing::TestParamInfo<PairDevice>& info) { return pairDeviceName(info.param); });

namespace
{
void checkBondDipoleMesh(PairDevice device, bool deviceMesh, std::size_t threads, bool polarize = false,
                         bool fullField = false, bool sparse = false)
{
  ForceField ff = makeWaterForceField();
  SCOPED_TRACE(::testing::Message() << "device mesh " << deviceMesh << ", polarization " << polarize
                                    << ", reciprocal " << fullField << ", sparse " << sparse);
  ff.useEwaldGuestPolarization = fullField;
  ff.computePolarization = polarize;
  ff.omitInterPolarization = false;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
  if (sparse)
  {
    ff.pseudoAtoms[1].polarizability = 0.0;
    // Keep the direct Ewald reference converged in the enlarged cell.
    ff.numberOfWaveVectors = int3(26, 26, 26);
    ff.reciprocalIntegerCutOffSquared = 26 * 26;
  }
  Component water = makeWater(ff);
  water.bondDipoles = {{0, 1, 0.37}, {0, 2, -0.21}};
  const SimulationBox box(25.0, 26.0, 27.0, 1.35, 1.48, 1.59);
  System system(ff, sparse ? box.scaled(1.6) : box, false, 300.0, 1e5, 1.0, {}, {water}, {}, {64}, 5);
  if (sparse)
  {
    // Interleaved charge-only and polarizable sites exercise compact charge indices.
    // The second pass below leaves neutral probes and inactive sites.
    auto atoms = system.spanOfMoleculeAtoms();
    for (std::size_t i = 0; i < atoms.size(); i += 6)
    {
      atoms[i].charge = 0.0;
      atoms[i + 2].charge = -atoms[i + 1].charge;
    }
  }
  RandomNumber random(783);
  randomizeConfiguration(system, random);
  auto settings = settingsFor(threads, 1.0, 0.45);
  settings.interpolationOrder = 6;
  settings.pairDevice = device;
  settings.deviceMesh = deviceMesh;
  settings.deviceBonded = true;
  settings.resident = true;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  EXPECT_EQ(engine.usesDeviceMesh(), deviceMesh);
  EXPECT_EQ(engine.usesResident(), deviceMesh);
  const bool cpu = device == PairDevice::CPU;
  for (int step = 0; step < 2; ++step)
  {
    SCOPED_TRACE(step);
    const auto exact = referenceGradients(system);
    const auto gradients = gradientsOf(system);
    const auto pressure = system.computeMolecularPressure().second;
    const auto energy = engine.computeGradients(system, true);
    if (polarize)
    {
      EXPECT_LT(exact.polarization, 0.0);
      EXPECT_NEAR(energy.polarization, exact.polarization, (fullField ? 2e-4 : (cpu ? 1e-10 : 1e-4)) * std::abs(exact.polarization));
    }
    EXPECT_NEAR(energy.moleculeMoleculeCharge, exact.moleculeMoleculeCharge,
                (cpu ? 1e-8 : 1e-4) * std::abs(exact.moleculeMoleculeCharge));
    EXPECT_NEAR(energy.ewald_self, exact.ewald_self, (cpu ? 1e-10 : 1e-5) * std::abs(exact.ewald_self));
    EXPECT_NEAR(energy.ewald_exclusion, exact.ewald_exclusion,
                (cpu ? 1e-10 : 1e-5) * std::abs(exact.ewald_exclusion));
    EXPECT_NEAR(energy.ewald_fourier, exact.ewald_fourier, 2e-5 * std::abs(exact.ewald_fourier));
    EXPECT_LT(rmsDifference(gradientsOf(system), gradients), 2e-4 * rmsNorm(gradients));
    EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), pressure), 2e-4 * maxAbs(pressure));
    const auto repeat = engine.computeGradients(system, false);
    EXPECT_NEAR(repeat.ewald_fourier, energy.ewald_fourier, 1e-8 * std::abs(energy.ewald_fourier));
    EXPECT_LT(rmsDifference(gradientsOf(system), gradients), 2e-4 * rmsNorm(gradients));
    // Rebuild after a box change, with no atomic charges left to populate the mesh.
    system.simulationBox = system.simulationBox.scaled(1.02);
    randomizeConfiguration(system, random);
    for (Atom& atom : system.spanOfMoleculeAtoms()) atom.charge = 0.0;
    engine.topologyChanged(system);
  }
}
}  // namespace

TEST(spatial_decomposition, bond_dipole_mesh_matches_direct_ewald)
{
  for (std::size_t threads : {1uz, 3uz}) checkBondDipoleMesh(PairDevice::CPU, false, threads);
  checkBondDipoleMesh(PairDevice::CPU, false, 2, true);
  checkBondDipoleMesh(PairDevice::CPU, false, 2, true, true);
}

namespace
{
void checkComponentEnergies(EnergyStatus& sampled, EnergyStatus& exact, std::size_t size, bool host)
{
  const auto compare = [](double actual, double expected)
  { EXPECT_NEAR(actual, expected, 3.e-4 * std::max(1.0, std::abs(expected))); };
  const auto comparePair = [&](const EnergyInter& actual, const EnergyInter& expected)
  {
    SCOPED_TRACE(::testing::Message() << "VDW " << actual.VanDerWaals.energy << " real " << actual.CoulombicReal.energy
                                      << " Fourier " << actual.CoulombicFourier.energy);
    compare(actual.VanDerWaals.energy, expected.VanDerWaals.energy);
    EXPECT_NEAR(actual.VanDerWaalsTailCorrection.energy, expected.VanDerWaalsTailCorrection.energy, 1.e-10);
    compare(actual.CoulombicReal.energy, expected.CoulombicReal.energy);
    compare(actual.CoulombicFourier.energy, expected.CoulombicFourier.energy);
  };
  compare(sampled.frameworkEnergy.energy, exact.frameworkEnergy.energy);
  compare(sampled.crossLinkEnergy.energy, exact.crossLinkEnergy.energy);
  compare(sampled.polarizationEnergy.energy, exact.polarizationEnergy.energy);
  for (std::size_t i = 0; i < size; ++i)
  {
    SCOPED_TRACE(i);
    const auto& intra = sampled.intraComponentEnergies[i];
    const auto& reference = exact.intraComponentEnergies[i];
    compare(intra.bond, reference.bond);
    compare(intra.bend, reference.bend);
    compare(intra.torsion, reference.torsion);
    compare(intra.improperTorsion, reference.improperTorsion);
    compare(intra.vanDerWaals, reference.vanDerWaals);
    compare(intra.coulomb, reference.coulomb);
    if (host) comparePair(sampled.frameworkComponentEnergy(0, i), exact.frameworkComponentEnergy(0, i));
    for (std::size_t j = 0; j < size; ++j)
    {
      SCOPED_TRACE(j);
      comparePair(sampled.componentEnergy(i, j), exact.componentEnergy(i, j));
    }
  }
}
}  // namespace

// Keep every probe and isolate a permanent source by subtracting direct Ewald fields.
void checkDirectPolarization(System full, EnergyStatus& sampled)
{
  const auto energy = full.computeTotalEnergies();
  const auto field = full.spanOfMoleculeElectricField();
  const auto atoms = full.spanOfMoleculeAtoms();
  const auto count = full.components.size();
  const double tolerance = 5.e-4 * std::abs(energy.polarization);
  std::vector<double> total(count);
  for (std::size_t i = 0; i < atoms.size(); ++i)
    total[atoms[i].componentId] -=
        0.5 * Interactions::scaledPolarizability(full.forceField, atoms[i]) * field[i].length_squared();
  double sum = 0.0;
  for (std::size_t target = 0; target < count; ++target)
  {
    EXPECT_NEAR(sampled.componentEnergy(target, target).directPolarizationTotal, total[target], tolerance);
    sum += sampled.componentEnergy(target, target).directPolarizationTotal;
  }
  EXPECT_NEAR(sum, sampled.polarizationEnergy.energy, 1.e-5 * std::abs(energy.polarization));
  for (std::size_t source = 0; source < count; ++source)
  {
    System partial = full;
    for (auto& atom : partial.spanOfMoleculeAtoms())
      if (atom.componentId == source) atom.charge = 0.0;
    for (auto& moment : partial.components[source].bondDipoles) moment.magnitude = 0.0;
    partial.computeNetCharge();
    (void)partial.computeTotalEnergies();
    const auto remaining = partial.spanOfMoleculeElectricField();
    std::vector<double> pair(count);
    for (std::size_t i = 0; i < atoms.size(); ++i)
      pair[atoms[i].componentId] -= 0.5 * Interactions::scaledPolarizability(full.forceField, atoms[i]) *
                                    double3::dot(field[i], field[i] - remaining[i]);
    for (std::size_t target = 0; target < count; ++target)
    {
      EXPECT_NEAR(sampled.componentEnergy(target, source).directPolarization, pair[target], tolerance)
          << "target " << target << " source " << source;
      total[target] -= pair[target];
    }
  }
  if (full.framework)
    for (std::size_t target = 0; target < count; ++target)
      EXPECT_NEAR(sampled.frameworkComponentEnergy(0, target).directPolarization, total[target], tolerance);
}

TEST(spatial_decomposition, host_mixture_direct_polarization_matches_direct_fields)
{
  for (bool moments : {false, true})
  for (bool ewald : {false, true})
  {
    SCOPED_TRACE(moments);
    SCOPED_TRACE(ewald);
    auto ff = makeWaterForceField();
    ff.computePolarization = true;
    ff.omitInterPolarization = false;
    ff.useEwaldGuestPolarization = ewald;
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
    auto water = makeWater(ff);
    auto empty = water;
    empty.name = "empty";
    auto other = water;
    other.name = "other";
    if (moments) other.bondDipoles = {{0, 1, 0.13}, {0, 2, -0.07}};
    const SimulationBox box(31.0, 32.0, 33.0, 1.35, 1.48, 1.59);
    System s(ff, box, false, 300.0, 1e5, 1.0, {}, {water, empty, other}, {}, {25, 0, 39}, 5);
    RandomNumber random(783);
    auto settings = settingsFor(2, 1.0, 0.45);
    settings.interpolationOrder = 6;
    SpatialDecompositionForceEngine engine(settings);
    EnergyStatus sampled;
    for (int step = 0; step < 2; ++step)
    {
      randomizeConfiguration(s, random);
      const auto exact = referenceGradients(s);
      const auto reference = gradientsOf(s);
      const auto pressure = s.computeMolecularPressure().second;
      auto energy = engine.computeGradients(s, true) + s.computeTailCorrectionEnergies();
      EXPECT_NEAR(energy.polarization, exact.polarization, 2.e-4 * std::abs(exact.polarization));
      EXPECT_LT(rmsDifference(gradientsOf(s), reference), 2.e-4 * rmsNorm(reference));
      EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), pressure), 2.e-4 * maxAbs(pressure));
      ASSERT_LT(energy.polarization, 0.0);
      const auto gradients = gradientsOf(s);
      engine.sampleBulkEnergy(s, energy, sampled);
      EXPECT_EQ(gradients, gradientsOf(s));
      checkDirectPolarization(s, sampled);
      for (auto target : {0uz, 2uz})
      {
        const auto& diagonal = sampled.componentEnergy(target, target);
        EXPECT_NEAR(diagonal.directPolarization + sampled.componentEnergy(target, 2 - target).directPolarization,
                    diagonal.directPolarizationTotal, 1.e-12 * std::abs(energy.polarization));
      }
    }
  }
}

TEST_P(SpatialDecompositionDevice, resident_mixture_energy_matches_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  for (bool fixedHost : {false, true})
    for (bool moments : {false, true})
      for (bool emptyFirst : {false, true})
      {
        SCOPED_TRACE(fixedHost);
        SCOPED_TRACE(moments);
        SCOPED_TRACE(emptyFirst);
        auto ff = makeWaterForceField();
        ff.computePolarization = ff.useEwaldGuestPolarization = moments;
        ff.omitInterPolarization = false;
        for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
        ff(0, 0).tailCorrectionEnergy = -2.0;
        auto water = makeWater(ff);
        auto other = water;
        other.name = "second";
        if (moments) other.bondDipoles = {{0, 1, 0.13}, {0, 2, -0.07}};
        const SimulationBox box(25.0, 26.0, 27.0, 1.35, 1.48, 1.59);
        std::optional<Framework> host;
        if (fixedHost)
        {
          const std::vector<Atom> unit = {Atom({0.96, 0.31, 0.5}, 0.37, 1.0, 0, 0, 0, false, true),
                                          Atom({0.04, 0.31, 0.5}, -0.12, 1.0, 0, 1, 0, false, true)};
          host.emplace(ff, "fixed", box, 1uz, unit, unit, int3(1, 1, 1));
          host->setBondDipoles({{0, 1, -0.31}});
        }
        System s(ff, fixedHost ? std::nullopt : std::optional{box}, false, 300.0, 1e5, 1.0, host, {water, other}, {},
                 {emptyFirst ? 0uz : 10uz, emptyFirst ? 27uz : 17uz}, 5);
        RandomNumber random(783);
        randomizeConfiguration(s, random);
        for (auto& atom : s.spanOfMoleculeAtoms())
          if (atom.type == 0) atom.charge += atom.componentId == 0 ? -0.01 : 0.03;
        s.computeNetCharge();
        if (fixedHost) s.precomputeTotalRigidEnergy();
        auto settings = settingsFor(2, 1.0, 0.45);
        settings.interpolationOrder = 6;
        settings.pairDevice = GetParam();
        settings.deviceMesh = settings.deviceBonded = settings.resident = true;
        SpatialDecompositionForceEngine engine(settings);
        s.timeStep = 1.e-5;
        engine.initialize(s);
        ASSERT_TRUE(engine.canSampleComponentEnergy());
        engine.computeGradients(s);
        for (int step = 0; step < 2; ++step)
        {
          auto e = engine.residentVelocityVerlet(s);
          e += Interactions::computeFrameworkMoleculeTailEnergy(
              s.forceField, s.simulationBox, s.spanOfFrameworkAtoms(), s.spanOfMoleculeAtoms());
          e += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
          auto sampled = engine.sampleComponentEnergy(s, e);
          engine.downloadResidentState(s);
          auto exact = s.computeMolecularPressure().first;
          checkComponentEnergies(sampled, exact, 2, fixedHost);
          if (moments) checkDirectPolarization(s, sampled);
          EXPECT_NEAR(sampled.totalEnergy.energy, e.potentialEnergy(), 3.e-4 * std::max(1.0, std::abs(e.potentialEnergy())));
        }
      }
}

TEST_P(SpatialDecompositionDevice, resident_sampling_follows_changed_guest_populations)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto ff = makeWaterForceField();
  ff(0, 0).tailCorrectionEnergy = -2.0;
  auto water = makeWater(ff);
  auto other = water;
  other.name = "second";
  other.bondDipoles = {{0, 1, 0.13}, {0, 2, -0.07}};
  auto settings = settingsFor(2, 1.0, 0.45);
  settings.interpolationOrder = 6;
  settings.pairDevice = GetParam();
  settings.deviceMesh = settings.deviceBonded = settings.resident = true;
  for (bool polarize : {false, true})
  {
    SCOPED_TRACE(polarize);
    ff.computePolarization = polarize;
    ff.omitInterPolarization = ff.useEwaldGuestPolarization = false;
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
    SpatialDecompositionForceEngine engine(settings);

    // Reuse a single engine across changes in the occupied components,
    // the number of dipoles and the total atom count.
    for (const auto& populations : std::vector<std::vector<std::size_t>>{{27, 0}, {10, 17}, {0, 27}, {12, 15}, {12, 0}})
    {
      SCOPED_TRACE(::testing::Message() << populations[0] << ", " << populations[1]);
      System s(ff, SimulationBox(25.0, 26.0, 27.0), false, 300.0, 1e5, 1.0, {}, {water, other}, {}, populations, 5);
      RandomNumber random(783);
      randomizeConfiguration(s, random);
      s.timeStep = 1.e-5;
      engine.computeGradients(s);
      ASSERT_TRUE(engine.canSampleComponentEnergy());
      auto e = engine.residentVelocityVerlet(s);
      e += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
      auto sampled = engine.sampleComponentEnergy(s, e);
      engine.downloadResidentState(s);
      auto exact = s.computeMolecularPressure().first;
      checkComponentEnergies(sampled, exact, 2, false);
      if (polarize)
      {
        ASSERT_LT(e.polarization, 0.0);
        checkDirectPolarization(s, sampled);
      }
    }
  }
}

TEST(spatial_decomposition, partial_reduction_descriptors_and_boundaries)
{
  for (const auto count : {0uz, 1uz, 2uz, 63uz, 64uz, 65uz, 127uz, 128uz, 129uz, 130uz, 256uz})
  {
    SCOPED_TRACE(count);
    const DevicePartialRows rows{.offset = 3, .rows = count, .columns = 2};
    const DevicePartialRows::Descriptor expected{7u, static_cast<std::uint32_t>(count), 2u, 32u};
    EXPECT_EQ(rows.descriptor(7, 32), expected);
    EXPECT_EQ(rows.compactSize(), 4 * ((count + 63) / 64));
    EXPECT_EQ(DevicePartialRows::sampleRows(count), 2 * (count / 128) + std::min(count % 128, 2uz));
    std::vector<float> raw(3 + 2 * count, 1.0f), compact(rows.compactSize());
    for (std::size_t i = 0; i < count; ++i)
    {
      compact[4 * (i / 64)] += 1.0f;
      compact[4 * (i / 64) + 3] += 1.0f;
    }
    double direct[2]{}, reduced[2]{};
    rows.sum(direct, raw);
    rows.sum(reduced, raw, compact);
    for (std::size_t j = 0; j < 2; ++j)
    {
      EXPECT_DOUBLE_EQ(direct[j], static_cast<double>(count));
      EXPECT_DOUBLE_EQ(reduced[j], direct[j]);
    }
  }
}

TEST_P(SpatialDecompositionDevice, resident_many_component_mixture_matches_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto ff = makeWaterForceField();
  auto water = makeWater(ff);
  water.bondDipoles = {{0, 1, 0.015}};
  // Bulk omits one transform. Cover both sides of the eight-grid batch
  // boundary, a final single grid and the narrower groups for wide rows.
  for (std::size_t count : {4uz, 5uz, 6uz, 8uz, 9uz, 10uz, 18uz, 36uz, 64uz})
  {
    SCOPED_TRACE(count);
    // Exercise the smaller work-groups for wide rows with a neutral species in the
    // middle. The strongest component is first, so the FFT order differs.
    std::vector<Component> components(count, water);
    if (count == 10)
      for (auto& component : components) component.bondDipoles.clear();
    for (std::size_t i = 0; i < components.size(); ++i) components[i].name = std::to_string(i);
    if (count > 12) components[12].bondDipoles.clear();
    System s(ff, SimulationBox(30.0, 31.0, 32.0), false, 300.0, 1e5, 1.0, {}, components, {},
             std::vector<std::size_t>(components.size(), 1), 5);
    RandomNumber random(783);
    randomizeConfiguration(s, random);
    for (auto& atom : s.spanOfMoleculeAtoms())
      atom.charge *= atom.componentId == 0 ? 0.25 : atom.componentId == 12 ? 0.0 : 0.05;
    s.computeNetCharge();
    auto settings = settingsFor(2, 1.0, 0.45);
    settings.interpolationOrder = 6;
    settings.pairDevice = GetParam();
    settings.deviceMesh = settings.deviceBonded = settings.resident = true;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(s);
    ASSERT_TRUE(engine.canSampleComponentEnergy());
    s.timeStep = 1.e-5;
    engine.computeGradients(s);
    const auto e = engine.residentVelocityVerlet(s);
    auto sampled = engine.sampleComponentEnergy(s, e);
    engine.sampleComponentEnergy(s, e, sampled);  // all spectrum slots must survive repeated sampling
    const auto transforms = count - 1 - (count > 12);
    const auto status = engine.writeStatus();
    EXPECT_NE(status.find(std::format("{} transforms, {} extra spectra, {} FFT batches", transforms, transforms - 1,
                                      (transforms + 7) / 8)), std::string::npos);
    EXPECT_EQ(status.contains("bond dipoles on the device"), count != 10);
    engine.downloadResidentState(s);
    auto exact = s.computeMolecularPressure().first;
    checkComponentEnergies(sampled, exact, components.size(), false);
  }
}

TEST_P(SpatialDecompositionDevice, fused_probe_interpolation_and_reaction_match_separate_passes)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  DeviceStep step;
  step.initialize(GetParam());
  auto& context = step.deviceContext();
  constexpr std::uint32_t guests = 162, atoms = 300;
  std::array<float, 4 * atoms> positions{}, zero{};
  std::array<float, 8 * guests> probes{};
  std::array<std::uint32_t, atoms> slots{};
  RandomNumber random(157);
  for (std::size_t i = 0; i < atoms; ++i)
  {
    slots[i] = atoms - 1 - static_cast<std::uint32_t>(i);
    for (std::size_t k = 0; k < 3; ++k)
      positions[4 * i + k] = static_cast<float>(24.0 * random.uniform());
    positions[4 * i + 3] = i % 2 ? 0.5f : -0.5f;
  }
  DeviceBufferOwner position, force, slot, sites, gradients;
  const auto upload = [&](DeviceBufferOwner& buffer, const auto& values)
  {
    if (!buffer) buffer.allocate(context, sizeof(values), DeviceMemory::Device);
    context.write(buffer.get(), 0, sizeof(values), values.data(), true);
  };
  upload(position, positions);
  upload(slot, slots);
  gradients.allocate(context, sizeof(probes), DeviceMemory::Device);
  // The small mesh also exercises the fallback when the weights do not fit.
  for (const int width : {12, 36})
    for (std::size_t order = 3; order <= 7; ++order)
    {
      SCOPED_TRACE(::testing::Message() << width << " order " << order);
      DeviceMesh mesh;
      mesh.initialize(context, order);
      mesh.setup({width, width, width}, 0.32, 1.0);
      mesh.setSlots(atoms);
      mesh.setDeviceDipoles(0, true);
      mesh.updateBox(SimulationBox(24.0, 24.0, 24.0));
      for (std::size_t i = 0; i < guests; ++i)
      {
        for (std::size_t k = 0; k < 3; ++k)
        {
          probes[8 * i + k] = positions[4 * slots[i] + k] * (static_cast<float>(width) / 24.0f);
          probes[8 * i + 4 + k] = static_cast<float>(random.uniform() - 0.5);
        }
        probes[8 * i + 3] = 1.0f;
      }
      const auto evaluate = [&](std::uint32_t count)
      {
        upload(force, zero);
        upload(sites, probes);
        mesh.enqueue(position.get(), force.get(), false);
        mesh.interpolateProbes(sites.get(), gradients.get(), position.get(), force.get(), slot.get(), guests, count);
        std::array<float, 8 * guests> field{}, curvature{};
        context.read(gradients.get(), 0, sizeof(field), field.data());
        context.read(sites.get(), 0, sizeof(curvature), curvature.data());
        context.finish();
        // Supply identical moments and isolate the reaction gradients.
        upload(force, zero);
        upload(sites, probes);
        mesh.enqueueReaction(position.get(), force.get(), sites.get(), guests, count);
        std::array<float, 4 * atoms> reaction{};
        context.read(force.get(), 0, sizeof(reaction), reaction.data());
        context.finish();
        return std::tuple{field, curvature, reaction};
      };
      auto [field, curvature, reaction] = evaluate(guests);
      auto [fused, cross, cached] = evaluate(atoms);
      const auto compare = [](const auto& a, const auto& b)
      {
        double error = 0.0, scale = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
          error = std::max(error, std::abs(static_cast<double>(a[i] - b[i])));
          scale = std::max(scale, std::abs(static_cast<double>(a[i])));
        }
        EXPECT_GT(scale, 0.0);
        EXPECT_LT(error, 2.e-5 * scale);
      };
      compare(field, fused);
      compare(curvature, cross);
      compare(reaction, cached);
    }
}

TEST_P(SpatialDecompositionDevice, mobile_framework_bond_dipoles_match_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  enum Layout
  {
    Flexible,
    FixedFlexible,
    OneRotor,
    TwoRotors,
    FlexibleNPT,
    RegularPairsNPT,
    ChargedGuestNPT,
    ChargesOnly,
    MixtureNPT,
    MixtureNPTPR,
    NoHostSources,
    RealGuestField,
    FrameworkField,
    RotorNPT,
    FixedNPT,
    MixedNPTPR,
    FixedChargesNPTPR,
    FixedNPTPR,
    FourAxes,
    FiveAxes,
    ManyAxesNPT,
    CacheLimit,
    OverLimit,
    RotorNPTPR,
    Empty,
    EmptyNPTPR
  };
  for (auto mode : {Flexible, FixedFlexible, OneRotor, TwoRotors, FlexibleNPT, RegularPairsNPT, ChargedGuestNPT, ChargesOnly,
                    MixtureNPT, MixtureNPTPR, NoHostSources, RealGuestField, FrameworkField,
                    RotorNPT, FixedNPT, MixedNPTPR, FixedChargesNPTPR, FixedNPTPR, FourAxes, FiveAxes, ManyAxesNPT, CacheLimit, OverLimit,
                    RotorNPTPR, Empty, EmptyNPTPR})
    for (bool polarize : {false, true})
    {
      if (mode == ChargesOnly && !polarize) continue;
      SCOPED_TRACE(mode);
      SCOPED_TRACE(polarize);
      const bool empty = mode == Empty || mode == EmptyNPTPR;
      const bool split = mode == RealGuestField || mode == FrameworkField;
      const bool mixture = mode == MixtureNPT || mode == MixtureNPTPR || mode == NoHostSources || split;
      const bool many = mode == ManyAxesNPT || mode == CacheLimit || mode == OverLimit;
      const bool multiAxis = mode == FourAxes || mode == FiveAxes || many;
      const bool tensor = (multiAxis && mode != ManyAxesNPT) || mode == MixedNPTPR || mode == FixedChargesNPTPR ||
                          mode == FixedNPTPR || mode == RotorNPTPR || mode == EmptyNPTPR || mode == MixtureNPTPR || split;
      const bool npt = tensor || mode == ManyAxesNPT || mode == FlexibleNPT || mode == RegularPairsNPT ||
                       mode == ChargedGuestNPT || mixture || mode == RotorNPT || mode == FixedNPT;
      const bool hasRotor = mode == OneRotor || mode == RotorNPT || mode == MixedNPTPR || mode == RotorNPTPR || empty;
      auto ff = makeWaterForceField();
      if (split)
      {
        const bool shorter = mode == FrameworkField;
        ff = ForceField({ff.pseudoAtoms[0], ff.pseudoAtoms[1],
                         PseudoAtom("hostO", true, 15.9996, 0.0, 0.0, 8, true),
                         PseudoAtom("hostH", true, 1.0008, 0.0, 0.0, 1, true)},
                        {VDWParameters(78.19743111, 3.16555789), VDWParameters(0.0, 1.0),
                         VDWParameters(48.0, 2.8), VDWParameters(0.0, 1.0)},
                        ForceField::MixingRule::Lorentz_Berthelot, shorter ? 5.0 : 10.0, 7.5, 9.0, false, false, true);
        ff.automaticEwald = false;
        ff.EwaldAlpha = 0.32;
        ff.numberOfWaveVectors = int3(14, 14, 14);
        ff.reciprocalCutOffSquared = std::numeric_limits<double>::max();
        ff.reciprocalIntegerCutOffSquared = 196;
        ff.setTruncationMethod(shorter ? ForceField::TruncationMethod::Switched
                                       : ForceField::TruncationMethod::ForceSwitched, polarize ? 4.0 : 0.0);
      }
      ff.computePolarization = polarize;
      ff.useEwaldGuestPolarization = polarize && !split;
      ff.omitInterPolarization = mode == FrameworkField;
      for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
      if (mode == ChargedGuestNPT || mixture) ff(0, 0).tailCorrectionEnergy = -2.0;
      auto water = makeWater(ff);
      if (mode != ChargedGuestNPT && mode != ChargesOnly) water.bondDipoles = {{0, 1, 0.13}, {0, 2, -0.07}};
      const SimulationBox box(25.0, 26.0, 27.0, 1.35, 1.48, 1.59);
      std::vector<Atom> unit = {Atom({0.96, 0.31, 0.5}, 0.37, 1.0, 0, 0, 0, false, true),
                                Atom({0.04, 0.31, 0.5}, -0.12, 1.0, 0, 1, 0, false, true),
                                Atom({0.08, 0.38, 0.51}, -0.25, 1.0, 0, 1, 0, false, true),
                                Atom({0.16, 0.39, 0.52}, 0.15, 1.0, 0, 1, 0, false, true)};
      if (many)
      {
        // Nine fixed sites give 36 distinct directions. Test both sides of the
        // flexible-cell cache limit and the direction-independent isotropic path.
        for (auto v : {double3(0.13, 0.21, 0.38), double3(0.21, 0.19, 0.51), double3(0.25, 0.29, 0.63),
                       double3(0.05, 0.37, 0.69), double3(0.16, 0.48, 0.39)})
          unit.emplace_back(v, 0.0, 1.0, 0, 1, 0, false, true);
      }
      const auto firstMobile = unit.size();
      if (mode == TwoRotors || multiAxis)
      {
        unit.emplace_back(double3(0.19, 0.46, 0.51), -0.07, 1.0, 0, 1, 0, false, true);
        unit.emplace_back(double3(0.23, 0.40, 0.56), 0.07, 1.0, 0, 1, 0, false, true);
      }
      if (mode == NoHostSources)
        for (auto& site : unit) site.charge = 0.0;
      if (split)
      {
        for (auto& site : unit) site.type += 2;
        unit[3].type = 2;
      }
      if (mode == RegularPairsNPT) unit[3].type = 0;  // Nonzero host-host Lennard-Jones term.
      Framework host(ff, "live", box, 1, unit, unit, {1, 1, 1});
      host.rigid = false;
      if (multiAxis)
      {
        host.groups = {{FrameworkGroupType::Fixed, {}}, {FrameworkGroupType::Flexible, {firstMobile, firstMobile + 1}}};
        for (std::size_t i = 0; i < firstMobile; ++i) host.groups[0].atoms.push_back(i);
        host.atomGroupIds.assign(unit.size(), 0);
        host.atomGroupIds[firstMobile] = host.atomGroupIds[firstMobile + 1] = 1;
        host.finalizeGroupCache();
      }
      else if (mode == TwoRotors)
      {
        host.groups = {{FrameworkGroupType::Fixed, {0}},
                       {FrameworkGroupType::Rigid, {1, 2}},
                       {FrameworkGroupType::Rigid, {3, 4, 5}}};
        host.atomGroupIds = {0, 1, 1, 2, 2, 2};
        host.computeGroupRigidProperties(ff);
      }
      else if (hasRotor)
      {
        host.groups = {{mode == RotorNPT || mode == RotorNPTPR ? FrameworkGroupType::Flexible : FrameworkGroupType::Fixed,
                        {0}},
                       {FrameworkGroupType::Rigid, {1, 2}},
                       {FrameworkGroupType::Flexible, {3}}};
        host.atomGroupIds = {0, 1, 1, 2};
        host.computeGroupRigidProperties(ff);
      }
      else if (mode == FixedFlexible || mode == FixedNPT || mode == FixedNPTPR || mode == FixedChargesNPTPR || split)
      {
        host.groups = {{FrameworkGroupType::Fixed, {0, 1}}, {FrameworkGroupType::Flexible, {2, 3}}};
        host.atomGroupIds = {0, 0, 1, 1};
        host.finalizeGroupCache();
      }
      host.intraMolecularPotentials.bonds = {BondPotential({0, 2}, BondType::Harmonic, {2500.0, 3.4})};
      host.intraMolecularPotentials.bends = {BendPotential({1, 2, 3}, BendType::Harmonic, {1000.0, 125.0})};
      // Exercise both sides of the scaled framework 1-4 cutoff.
      host.connectivityTable = ConnectivityTable(unit.size());
      for (std::size_t i = 1; i < 4; ++i)
      {
        host.connectivityTable[i - 1, i] = true;
        host.connectivityTable[i, i - 1] = true;
      }
      host.intra14ChargeChargeScaling = (mode == Flexible || mode == RegularPairsNPT) ? 1.0 : 0.5;
      if (mode == RegularPairsNPT)
      {
        // With 1-2 and 1-3 exclusions only (0,3) remains. Both unscaled
        // terms belong on the GPU neighbour list, including under strain.
        host.intra14VanDerWaalsScaling = 1.0;
        host.intraMolecularPotentials.vanDerWaals.emplace_back(std::array{0uz, 3uz}, ff(0, 0), 1.0);
        host.intraMolecularImageShifts.vanDerWaals.resize(1);
      }
      if (split)
      {
        host.intra14VanDerWaalsScaling = 0.5;
        host.intraMolecularPotentials.vanDerWaals.emplace_back(std::array{0uz, 3uz}, ff(2, 2), 0.5);
        host.intraMolecularImageShifts.vanDerWaals.resize(1);
      }
      host.intraMolecularPotentials.coulombs = {
          CoulombPotential({0, 3}, CoulombType::Coulomb, unit[0].charge, unit[3].charge, host.intra14ChargeChargeScaling)};
      host.intraMolecularImageShifts.bonds.push_back({int3{}, int3(1, 0, 0)});
      host.intraMolecularImageShifts.bends.resize(1);
      host.intraMolecularImageShifts.coulombs.resize(1);
      if (mode == FixedFlexible && !polarize) ff.cutOffCoulomb = 4.5;
      std::vector<Component::BondDipole> dipoles = {{0, 1, -0.31}, {1, 2, 0.16}, {2, 3, -0.09}};
      // Two fixed charges with a face-crossing separation, but no fixed dipole. Their Fourier
      // power is reusable across sheared cells, including after a resident restart.
      if (mode == FixedChargesNPTPR) dipoles.erase(dipoles.begin());
      if (mode == TwoRotors) dipoles.push_back({3, 5, 0.12});
      if (multiAxis)
      {
        host.intraMolecularPotentials = {};
        host.intraMolecularImageShifts = {};
        host.connectivityTable = ConnectivityTable(unit.size());
        dipoles.push_back({0, 2, -0.07});
        if (mode != FourAxes) dipoles.push_back({0, 3, 0.05});
        if (many)
        {
          dipoles.push_back({1, 3, -0.035});
          for (std::size_t j = 4; j < firstMobile; ++j)
            for (std::size_t i = 0; i < j; ++i)
              if (dipoles.size() < (mode == CacheLimit ? 32uz : 33uz)) dipoles.push_back({i, j, 0.015});
        }
        dipoles.push_back({3, firstMobile, 0.11});
        dipoles.push_back({firstMobile, firstMobile + 1, -0.13});
      }
      if (mode == NoHostSources)
        for (auto& dipole : dipoles) dipole.magnitude = 0.0;
      if (mode != ChargesOnly) host.setBondDipoles(dipoles);
      std::vector<std::size_t> populations;
      if (!empty) populations = {27};
      if (mixture) populations = {10, mode == MixtureNPT ? 0uz : 11uz, mode == MixtureNPT ? 17uz : 6uz};
      std::vector<Component> components(populations.size(), water);
      if (mixture)
      {
        // Cover a gap in the component ids, a charge-only species and different moment counts.
        components[1].name = "charges";
        components[1].bondDipoles.clear();
        components[2].name = "one moment";
        components[2].bondDipoles = {{1, 2, -0.23}};
        if (mode == NoHostSources && !polarize)
        {
          // Keep the last guest in slot 255. The packed host needs a distinct molecule index.
          populations.resize(256, 0);
          components.resize(256, water);
          std::swap(populations[2], populations.back());
          std::swap(components[2], components.back());
          for (std::size_t i = 2; i < 255; ++i) components[i].name = std::to_string(i);
        }
      }
      System s(ff, std::nullopt, false, 300.0, 1e5, 1.0, {host}, components, {}, populations, 5);
      RandomNumber random(783);
      if (!empty) randomizeConfiguration(s, random);
      if (mode == ChargedGuestNPT || mixture)
      {
        for (auto& atom : s.spanOfMoleculeAtoms())
          if (atom.type == 0) atom.charge += mixture && atom.componentId == 0 ? -0.01 : 0.03;
        s.computeNetCharge();
      }
      s.initializeFrameworkGroupData();
      s.precomputeTotalRigidEnergy();
      auto settings = settingsFor(2, 1.0, 0.45);
      // A framework atom travels 0.0001 A per step. Force a replay even
      // after reinitialization and compare the barostat to direct Ewald.
      if (mixture) settings.pruneSkin = 0.0001;
      settings.interpolationOrder = 6;
      settings.pairDevice = GetParam();
      settings.deviceMesh = settings.deviceBonded = settings.resident = true;
      SpatialDecompositionForceEngine engine(settings);
      s.timeStep = 1.e-5;
      if (npt)
      {
        s.molecularDynamicsEnsemble = tensor ? MolecularDynamicsEnsemble::NPTPR : MolecularDynamicsEnsemble::NPT;
        const auto cell = mode == FixedNPTPR ? CellMinimizationType::RegularUpperTriangle
                                             : tensor ? CellMinimizationType::Regular : CellMinimizationType::Isotropic;
        s.thermobarostat = Thermobarostat(s.molecularDynamicsEnsemble, cell, MonoclinicAngleType::Beta,
                                         300.0, s.pressure, s.timeStep,
                                         barostatTranslationalDegreesOfFreedom(s, BarostatCoupling::Molecular), 3, 1, 1.0);
        s.thermobarostat->initialize(random);
        s.thermobarostat->logVolumePosition = std::log(s.simulationBox.volume);
        if (tensor)
        {
          auto& rate = s.thermobarostat->cellVelocity;
          rate = double3x3(0.8, -0.5, 0.3);
          rate.bx = 0.4;
          rate.cy = -0.25;
          if (mode != FixedNPTPR)
          {
            rate.ay = rate.bx;
            rate.bz = rate.cy;
          }
        }
        else
          s.thermobarostat->logVolumeVelocity = mode == RotorNPT ? -4.5 : 4.5;
      }
      if (polarize || npt)
      {
        s.setThermostat(Thermostat(3, 1, 0.15));
        s.thermostat->initialize(random);
      }
      engine.initialize(s);
      ASSERT_TRUE(engine.usesResident());
      ASSERT_TRUE(engine.canSampleComponentEnergy());
      if (mixture)
      {
        const int permanent = mode == MixtureNPTPR || split ? 3 : 2;
        const int transforms = permanent + (ff.useEwaldGuestPolarization ? (mode == MixtureNPT ? 2 : 3) : 0);
        EXPECT_TRUE(engine.writeStatus().contains(std::format("{} transforms,", transforms)));
        // A guest identity change can preserve both atom and molecule counts.
        // The framework is packed after the guests and needs a new topology.
        auto changed = s;
        --changed.numberOfMoleculesPerComponent[0];
        ++changed.numberOfMoleculesPerComponent[1];
        EXPECT_THROW(engine.computeGradients(changed), std::runtime_error);
      }
      if (mode == RegularPairsNPT)
        EXPECT_NE(engine.writeStatus().find("28 molecules, 2 bonded and non-excluded"), std::string::npos);
      if (multiAxis)
      {
        const auto label = mode == FourAxes ? "4 axes" : mode == FiveAxes ? "5 axes" :
                           mode == CacheLimit ? "32 axes" : "isotropic tensor";
        const std::string expected = mode == OverLimit ? "fixed bond correction: live mesh solve"
                                                       : std::format("cached fixed bond spectra: {}", label);
        EXPECT_NE(engine.writeStatus().find(expected), std::string::npos);
      }
      ASSERT_EQ(s.frameworkGroupData.size(), host.numberOfRigidGroups());
      for (std::size_t r = 0; r < host.numberOfRigidGroups(); ++r)
        Integrators::initializeFrameworkGroupVelocity(random, s.frameworkGroupData[r], host.groups[1 + r], 300.0);
      if (mode != TwoRotors)
        s.spanOfFrameworkDynamics()[multiAxis ? firstMobile : hasRotor ? 3 : 2].velocity.y = 0.3;
      // Give the flexible sites a measurable contribution to the barostat kinetic virial.
      if (npt) s.spanOfFrameworkDynamics()[multiAxis ? firstMobile + 1 : host.fixedAtomCount ? 3 : 0].velocity.x = 10.0;
      const auto original = s.atomData;
      const auto check = [&](const RunningEnergy& energy)
      {
        const auto gradients = s.atomDynamics;
        const auto exact = referenceGradients(s);
        const auto pressure = s.computeMolecularPressure().second;
        const auto near = [](double actual, double expected)
        { EXPECT_NEAR(actual, expected, 3.e-4 * std::max(1.0, std::abs(expected))); };
        near(energy.ewald_fourier, exact.ewald_fourier);
        near(energy.ewald_exclusion, exact.ewald_exclusion);
        near(energy.polarization, exact.polarization);
        near(energy.frameworkMoleculeVDW, exact.frameworkMoleculeVDW);
        near(energy.frameworkMoleculeCharge, exact.frameworkMoleculeCharge);
        near(energy.intraCoul, exact.intraCoul);
        near(energy.intraVDW, exact.intraVDW);
        near(energy.bond, exact.bond);
        near(energy.bend, exact.bend);
        near(energy.potentialEnergy(), exact.potentialEnergy());
        for (std::size_t i = host.fixedAtomCount; i < unit.size(); ++i)
          EXPECT_LT((gradients[i].gradient - s.atomDynamics[i].gradient).length(),
                    5.e-4 * std::max(1.0, s.atomDynamics[i].gradient.length()))
              << i;
        EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), pressure), 5.e-4 * maxAbs(pressure));
      };
      check(engine.computeGradients(s, true));
      System direct = s;
      referenceGradients(direct);
      Integrators::updateCenterOfMassAndQuaternionGradients(
          direct.moleculeData, direct.spanOfMoleculeAtoms(), direct.spanOfMoleculeDynamics(), direct.components,
          direct.spanOfGroupData(), direct.framework, direct.spanOfFrameworkDynamics(),
          direct.spanOfFrameworkGroupData());
      RunningEnergy last;
      for (int step = 0; step < 5; ++step)
      {
        if (step == 2 && (multiAxis || mixture || mode == TwoRotors || mode == RotorNPT || mode == FixedNPTPR ||
                          mode == FixedChargesNPTPR || mode == EmptyNPTPR))
        {
          engine.downloadResidentState(s);
          engine.initialize(s);
          engine.computeGradients(s);
        }
        last = engine.residentVelocityVerlet(s);
        // Sampling between steps must not change the mesh, forces or trajectory.
        if (step == 1) EXPECT_NEAR(engine.sampleComponentEnergy(s, last).totalEnergy.energy, last.potentialEnergy(), 1.e-8);
        const auto reference = molecularDynamicsStep(direct);
        if (npt)
        {
          EXPECT_NE(s.simulationBox.volume, box.volume);
          EXPECT_NEAR(s.simulationBox.volume, direct.simulationBox.volume, 1.e-6);
          if (tensor)
          {
            EXPECT_LT(maxAbsDifference(s.simulationBox.cell, direct.simulationBox.cell), 1.e-8);
            EXPECT_LT(maxAbsDifference(s.thermobarostat->cellVelocity, direct.thermobarostat->cellVelocity), 1.e-6);
          }
          else
            EXPECT_NEAR(s.thermobarostat->logVolumeVelocity, direct.thermobarostat->logVolumeVelocity, 1.e-6);
        }
        EXPECT_NEAR(last.translationalKineticEnergy, reference.translationalKineticEnergy,
                    2.e-5 * std::max(1.0, reference.translationalKineticEnergy));
        EXPECT_NEAR(last.rotationalKineticEnergy, reference.rotationalKineticEnergy,
                    2.e-5 * std::max(1.0, reference.rotationalKineticEnergy));
      }
      if (mixture) EXPECT_GT(engine.timings().pruneReplays, 0uz);
      if (mode == FlexibleNPT || mode == RotorNPTPR) EXPECT_GT(engine.timings().residentReuse, 0uz);
      // The driver adds the two tail corrections to the integrator result.
      auto complete = last;
      complete += Interactions::computeFrameworkMoleculeTailEnergy(
          s.forceField, s.simulationBox, s.spanOfFrameworkAtoms(), s.spanOfMoleculeAtoms());
      complete += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
      auto sampled = engine.sampleComponentEnergy(s, complete);
      engine.downloadResidentState(s);
      check(last);
      auto exactStatus = s.computeMolecularPressure().first;
      EXPECT_NEAR(sampled.totalEnergy.energy, complete.potentialEnergy(), 1.e-8);
      checkComponentEnergies(sampled, exactStatus, populations.size(), true);
      if (polarize && mixture) checkDirectPolarization(s, sampled);
      for (std::size_t i = 0; i < s.atomData.size(); ++i)
        EXPECT_LT((s.atomData[i].position - direct.atomData[i].position).length(), 1.e-6) << i;
      for (std::size_t i = host.fixedAtomCount; i < unit.size(); ++i)
        EXPECT_LT((s.atomDynamics[i].velocity - direct.atomDynamics[i].velocity).length(), 2.e-5) << i;
      for (std::size_t r = 0; r < host.numberOfRigidGroups(); ++r)
      {
        const auto& rotor = s.frameworkGroupData[r];
        const auto& expected = direct.frameworkGroupData[r];
        EXPECT_LT((rotor.velocity - expected.velocity).length(), 2.e-5);
        EXPECT_LT((rotor.centerOfMassPosition - expected.centerOfMassPosition).length(), 1.e-6);
        const auto& ids = host.groups[1 + r].atoms;
        const auto arm = s.atomData[ids.back()].position - s.atomData[ids.front()].position;
        const auto initial = original[ids.back()].position - original[ids.front()].position;
        EXPECT_NEAR(arm.length(), initial.length(), 1.e-10);
        EXPECT_GT((arm - initial).length(), 1.e-6);
      }
      for (std::size_t i = 0; i < host.fixedAtomCount; ++i)
      {
        const auto expected = s.simulationBox.cell * (box.inverseCell * original[i].position);
        EXPECT_LT((s.atomData[i].position - expected).length(), 1.e-10);
        EXPECT_EQ(s.atomDynamics[i].velocity.length(), 0.0);
      }
      const auto moving = multiAxis ? firstMobile : 2uz;
      EXPECT_GT((s.atomData[moving].position - original[moving].position).length(), 1.e-6);
    }
}

TEST_P(SpatialDecompositionDevice, framework_bond_dipoles_match_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  for (bool moments : {false, true})
  for (int mode = moments ? 0 : 1; mode < 5; ++mode)
  {
    SCOPED_TRACE(moments);
    SCOPED_TRACE(mode);
    auto ff = makeWaterForceField();
    ff.computePolarization = mode != 0;
    ff.omitInterPolarization = mode == 1;
    ff.useEwaldGuestPolarization = mode >= 3;
    if (mode == 4)
    {
      using P = ForceFieldSettings::Polarization;
      ff.settings.polarization = {P::Model::Mutual, P::Damping::TholeFull, 0.025, 1.e-6, 100};
    }
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
    auto water = makeWater(ff);
    if (moments && mode != 1) water.bondDipoles = {{0, 1, 0.13}, {0, 2, -0.07}};
    const SimulationBox box(25.0, 26.0, 27.0, 1.35, 1.48, 1.59);
    const std::vector<Atom> unit = {Atom({0.96, 0.31, 0.5}, 0.37, 1.0, 0, 0, 0, false, true),
                                    Atom({0.04, 0.31, 0.5}, -0.12, 1.0, 0, 1, 0, false, true),
                                    Atom({0.08, 0.38, 0.51}, -0.25, 1.0, 0, 1, 0, false, true)};
    Framework host(ff, "fixed", box, 1, unit, unit, {1, 1, 1});
    if (moments) host.setBondDipoles({{0, 1, -0.31}, {1, 2, 0.16}});
    System s(ff, std::nullopt, false, 300.0, 1e5, 1.0, {host}, {water}, {}, {27}, 5);
    RandomNumber random(783);
    randomizeConfiguration(s, random);
    s.precomputeTotalRigidEnergy();
    auto settings = settingsFor(2, 1.0, 0.45);
    settings.interpolationOrder = 6;
    settings.pairDevice = GetParam();
    settings.deviceMesh = settings.deviceBonded = settings.resident = true;
    if (!ff.mutualPolarization())
    {
      auto hostSettings = settings;
      hostSettings.resident = false;
      SpatialDecompositionForceEngine hostEngine(hostSettings);
      for (int step = 0; step < 2; ++step)
      {
        const auto energy = hostEngine.computeGradients(s) + s.computeTailCorrectionEnergies();
        ASSERT_TRUE(hostEngine.componentEnergyReady());
        auto sample = hostEngine.sampleComponentEnergy(s, energy);
        auto reference = s.computeMolecularPressure().first;
        checkComponentEnergies(sample, reference, 1, true);
      }
    }
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(s);
    ASSERT_TRUE(engine.usesResident());
    s.timeStep = 1.e-5;
    for (int step = 0; step < 2; ++step)
    {
      SCOPED_TRACE(step);
      const auto exact = referenceGradients(s);
      const auto gradients = gradientsOf(s);
      const auto pressure = s.computeMolecularPressure().second;
      const auto energy = engine.computeGradients(s, true);
      const auto near = [](double actual, double expected)
      { EXPECT_NEAR(actual, expected, 2.e-4 * std::max(1.0, std::abs(expected))); };
      near(energy.frameworkMoleculeVDW, exact.frameworkMoleculeVDW);
      near(energy.frameworkMoleculeCharge, exact.frameworkMoleculeCharge);
      near(energy.ewald_fourier, exact.ewald_fourier);
      near(energy.polarization, exact.polarization);
      if (mode) EXPECT_LT(exact.polarization, -1.e-5);
      EXPECT_LT(rmsDifference(gradientsOf(s), gradients), 3.e-4 * rmsNorm(gradients));
      EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), pressure), 3.e-4 * maxAbs(pressure));
      auto last = energy;
      for (int i = 0; i < 5; ++i) last = engine.residentVelocityVerlet(s);
      engine.downloadResidentState(s);
      const auto final = referenceGradients(s);
      near(last.frameworkMoleculeCharge, final.frameworkMoleculeCharge);
      near(last.frameworkMoleculeVDW, final.frameworkMoleculeVDW);
      near(last.polarization, final.polarization);
      randomizeConfiguration(s, random);
    }
  }
}

TEST_P(SpatialDecompositionDevice, bond_dipole_mesh_matches_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  for (bool mesh : {false, true}) checkBondDipoleMesh(GetParam(), mesh, 2);
  checkBondDipoleMesh(GetParam(), true, 2, true);
  for (bool mesh : {false, true}) checkBondDipoleMesh(GetParam(), mesh, 2, true, true);
  checkBondDipoleMesh(GetParam(), true, 2, true, true, true);
}

TEST_P(SpatialDecompositionDevice, engine_device_pair_kernel_agrees_with_double_rigid_water)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // the device kernel: single-precision pair geometry with the minimum image of wrapped positions, closed-form
  // erfc, single-precision accumulation of the per-atom forces and per-cluster partial sums
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairDevice = pairDevice;
  settings.deviceMesh = false;
  settings.deviceBonded = false;
  expectKernelAgreesWithScalar(settings,
                               {.vdw = 1e-6, .charge = 1e-4, .total = 1e-5, .gradient = 1e-5, .pressure = 1e-5});
}

// An atom just below the periodic boundary wraps to exactly x = L: the coarse cell of the device list has to follow
// that wrapped position (the last cell), or the pair across the boundary falls outside its cell stencil and is lost.
TEST_P(SpatialDecompositionDevice, engine_device_keeps_the_pair_across_the_boundary_of_an_atom_wrapped_onto_it)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  ForceField forceField({{"M", false, 16.0, 0.0, 0.0, 8, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 8.0, 8.0, 8.0, true, false, false);
  Component particle(forceField, "particle", 16.0, 1.0e6, 0.011, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                     ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  const SimulationBox box(40.0, 40.0, 40.0);
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, std::nullopt, {particle}, {}, {2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(-1.0e-17, 20.0, 20.0);
  atoms[1].position = double3(36.5, 20.0, 20.0);

  const double reference = system.computeTotalEnergies().moleculeMoleculeVDW;
  ASSERT_LT(reference, -1.0);

  // cutoff 8 + skin 1: 40 / 9 = 4 device cells along x, where the periodic shift comes from the cells alone
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairDevice = pairDevice;
  settings.deviceMesh = false;
  settings.deviceBonded = false;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  const RunningEnergy energy = engine.computeGradients(system, false);
  EXPECT_NEAR(energy.moleculeMoleculeVDW, reference, 1e-4 * std::abs(reference));
}

// No guest atoms, from the start or after the last one left (a low-pressure muVT or HMC run): the device buffers
// were never allocated (or the cluster count is zero) and the kernels still launched one work-group on them.
TEST_P(SpatialDecompositionDevice, engine_device_handles_a_system_without_atoms)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  ForceField forceField({{"M", false, 16.0, 0.0, 0.0, 8, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 8.0, 8.0, 8.0, true, false, false);
  Component particle(forceField, "particle", 16.0, 1.0e6, 0.011,
                     {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, ConnectivityTable(1),
                     Potentials::IntraMolecularPotentials{}, 0, 0);
  const SimulationBox box(40.0, 40.0, 40.0);
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairDevice = pairDevice;
  settings.deviceMesh = false;
  settings.deviceBonded = false;

  System empty(forceField, box, false, 300.0, 1.0e4, 1.0, std::nullopt, {particle}, {}, {0}, 5);
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(empty);
  RunningEnergy energy{};
  ASSERT_NO_THROW(energy = engine.computeGradients(empty, false));
  EXPECT_EQ(energy.moleculeMoleculeVDW, 0.0);

  System system(forceField, box, false, 300.0, 1.0e4, 1.0, std::nullopt, {particle}, {}, {2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(10.0, 20.0, 20.0);
  atoms[1].position = double3(13.5, 20.0, 20.0);
  SpatialDecompositionForceEngine shrinking(settings);
  shrinking.initialize(system);
  EXPECT_LT(shrinking.computeGradients(system, false).moleculeMoleculeVDW, -1.0);
  system.deleteMolecule(0, 0, system.spanOfMolecule(0, 0));
  system.deleteMolecule(0, 0, system.spanOfMolecule(0, 0));
  ASSERT_EQ(system.spanOfMoleculeAtoms().size(), 0uz);
  ASSERT_NO_THROW(energy = shrinking.computeGradients(system, false));
  EXPECT_EQ(energy.moleculeMoleculeVDW, 0.0);
}

// The pair table of the kernels is plain Lennard-Jones, but a 1-4 pair can have its own potential ('parameters14').
// The bonded kernel only has the Lennard-Jones form: such a term stays on the host instead of being dropped.
TEST_P(SpatialDecompositionDevice, engine_device_keeps_a_non_lennard_jones_1_4_pair)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  for (const bool morse14 : {false, true})
  {
    ForceField forceField({{"M", false, 16.0, 0.0, 0.0, 8, false}}, {{100.0, 3.0}},
                          ForceField::MixingRule::Lorentz_Berthelot, 8.0, 8.0, 8.0, true, false, false);
    forceField.setPair14SelfInteraction(
        0, morse14 ? VDWParameters(double4(50.0, 1.0, 5.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::Morse)
                   : VDWParameters(70.0, 3.0));
    std::vector<Atom> sites;
    for (std::size_t i = 0; i < 4; ++i)
    {
      sites.push_back(Atom(double3(1.6 * static_cast<double>(i), 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false));
    }
    // a bonded chain without bonded terms: its end atoms are the only 1-4 pair, with the 1-4 table of the force field
    ConnectivityTable connectivity(4);
    for (std::size_t i = 0; i + 1 < 4; ++i)
    {
      connectivity[i, i + 1] = true;
      connectivity[i + 1, i] = true;
    }
    Component chain(forceField, "chain", 64.0, 1.0e6, 0.011, sites, connectivity, Potentials::IntraMolecularPotentials{},
                    0, 0);
    chain.rigid = false;
    chain.buildFragmentGraph({});
    chain.intra14VanDerWaalsScaling = 0.5;
    chain.buildIntraMolecularNonBondedPairs(forceField);
    ASSERT_EQ(chain.intraMolecularPotentials.exclusions.scaledPairs.size(), 1uz);

    System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1.0e4, 1.0, std::nullopt, {chain}, {}, {1}, 5);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t i = 0; i < 4; ++i) atoms[i].position = double3(10.0 + 1.6 * static_cast<double>(i), 20.0, 20.0);

    std::string reason;
    EXPECT_EQ(DeviceStep::supportsBonded(system, reason), !morse14) << reason;

    const double reference = system.computeTotalEnergies().intraVDW;
    ASSERT_NE(reference, 0.0);
    SpatialDecompositionSettings settings = settingsFor(1);
    settings.pairDevice = pairDevice;
    settings.deviceMesh = false;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    const RunningEnergy energy = engine.computeGradients(system, false);
    EXPECT_NEAR(energy.intraVDW, reference, 1e-4 * std::abs(reference)) << "Morse " << morse14;
  }
}

// A scaled (1-4) pair of a molecule that reaches past half the box (a long chain, a macrocycle): the host evaluates
// it at the minimum image and adds the image-shift part of its virial, (dr - (r_A - r_B)) (x) g_A. The device
// bonded kernel took the stored separation (here beyond the cutoff, so no energy at all) and no strain.
TEST_P(SpatialDecompositionDevice, engine_device_scaled_pair_takes_the_minimum_image_and_its_virial)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  ForceField forceField({{"M", false, 16.0, 0.0, 0.0, 8, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 8.0, 8.0, 8.0, true, false, false);
  std::vector<Atom> sites;
  for (std::size_t i = 0; i < 4; ++i)
  {
    sites.push_back(Atom(double3(5.0 * static_cast<double>(i), 0.0, 0.0), 0.0, 1.0, 0, 0, 0, false, false));
  }
  // a bonded chain without bonded terms: its end atoms are the only non-excluded pair, scaled by one half
  ConnectivityTable connectivity(4);
  for (std::size_t i = 0; i + 1 < 4; ++i)
  {
    connectivity[i, i + 1] = true;
    connectivity[i + 1, i] = true;
  }
  Component chain(forceField, "chain", 64.0, 1.0e6, 0.011, sites, connectivity, Potentials::IntraMolecularPotentials{},
                  0, 0);
  chain.rigid = false;
  chain.buildFragmentGraph({});
  chain.intra14VanDerWaalsScaling = 0.5;
  chain.buildIntraMolecularNonBondedPairs(forceField);
  ASSERT_EQ(chain.intraMolecularPotentials.exclusions.scaledPairs.size(), 1uz);

  // box 20 A (cutoff 8 + skin 1 fits in half of it); the stored 1-4 separation is 15.1 A, beyond the cutoff, its
  // minimum image about 5.3 A (off-axis, so that the image-shift virial has off-diagonal elements)
  for (const bool triclinic : {false, true})
  {
    const SimulationBox box = triclinic ? SimulationBox(20.0, 20.0, 20.0, 90.0 * std::numbers::pi / 180.0,
                                                        100.0 * std::numbers::pi / 180.0,
                                                        95.0 * std::numbers::pi / 180.0)
                                        : SimulationBox(20.0, 20.0, 20.0);
    System system(forceField, box, false, 300.0, 1.0e4, 1.0, std::nullopt, {chain}, {}, {1}, 5);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    atoms[0].position = double3(1.0, 10.0, 10.0);
    atoms[1].position = double3(6.0, 10.5, 10.0);
    atoms[2].position = double3(11.0, 11.0, 10.5);
    atoms[3].position = double3(16.0, 11.5, 11.0);

    SpatialDecompositionSettings hostSettings = settingsFor(1);
    hostSettings.pairDevice = pairDevice;
    hostSettings.deviceMesh = false;
    hostSettings.deviceBonded = false;
    SpatialDecompositionForceEngine host(hostSettings);
    host.initialize(system);
    EXPECT_FALSE(host.usesDeviceBonded());
    const RunningEnergy hostEnergy = host.computeGradients(system, true);
    const std::vector<double3> hostGradient = gradientsOf(system);
    ASSERT_NE(hostEnergy.intraVDW, 0.0) << "triclinic " << triclinic;

    SpatialDecompositionSettings settings = hostSettings;
    settings.deviceBonded = true;
    SpatialDecompositionForceEngine device(settings);
    device.initialize(system);
    ASSERT_TRUE(device.usesDeviceBonded());
    const RunningEnergy energy = device.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);

    EXPECT_NEAR(energy.intraVDW, hostEnergy.intraVDW, 1e-5 * std::abs(hostEnergy.intraVDW)) << "triclinic " << triclinic;
    EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient)) << "triclinic " << triclinic;
    EXPECT_GT(maxAbs(host.molecularPressureTensor()), 0.0);
    EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
              1e-5 * maxAbs(host.molecularPressureTensor()))
        << "triclinic " << triclinic;
  }
}

TEST_P(SpatialDecompositionDevice, engine_device_kernel_follows_a_cutoff_change)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  for (const bool withCharge : {false, true})
  {
    SpatialDecompositionSettings settings = settingsFor(1);
    settings.pairDevice = pairDevice;
    expectKernelFollowsACutoffChange(settings, withCharge, 1e-5);
  }
}

// The device mesh in a triclinic cell with an even, coarse mesh (the Nyquist modes carry weight): the device backward
// real transform folds any imaginary part of the self-conjugate planes into the potential, so the influence function
// must keep those planes Hermitian for the device forces to match the host mesh.
TEST_P(SpatialDecompositionDevice, engine_device_mesh_matches_host_in_a_triclinic_cell_with_an_even_mesh)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  ForceField forceField = ForceField(
      {{"CH2", false, 14.02658, 0.0, 0.0, 8, false}, {"O", false, 15.9994, 0.0, 0.0, 8, false}},
      {{56.0, 3.96}, {80.0, 3.1}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  ConnectivityTable connectivityTable(3);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;
  Potentials::IntraMolecularPotentials intraMolecularPotentials{};
  intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                                    BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.43})};
  intraMolecularPotentials.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0})};
  Component chain = Component(
      forceField, "chain", 500.0, 4871800.0, 0.0993,
      {Atom({0.0, 0.0, 0.0}, 0.3, 1.0, 0, 0, 0, false, false), Atom({1.54, 0.0, 0.0}, 0.2, 1.0, 0, 0, 0, false, false),
       Atom({2.1, 1.3, 0.0}, -0.5, 1.0, 0, 1, 0, false, false)},
      connectivityTable, intraMolecularPotentials, 5, 21);
  const SimulationBox box(30.0, 31.0, 29.0, 100.0 * (std::numbers::pi / 180.0), 95.0 * (std::numbers::pi / 180.0),
                          75.0 * (std::numbers::pi / 180.0));
  System system = System(forceField, box, false, 300.0, 1e5, 1.0, {}, {chain}, {}, {300}, 5);
  RandomNumber random(3);
  randomizeConfiguration(system, random);

  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.meshSpacing = 1.875;
  hostSettings.deviceMesh = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  EXPECT_FALSE(host.usesDeviceMesh());
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = hostSettings;
  settings.deviceMesh = true;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  ASSERT_TRUE(device.usesDeviceMesh());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_NEAR(energy.ewald_fourier, hostEnergy.ewald_fourier, 1e-5 * std::abs(hostEnergy.ewald_fourier));
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()));
}

TEST_P(SpatialDecompositionDevice, engine_device_pair_kernel_without_pruning_rigid_water)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // no pruning: the lane lists hold the whole outer list (cutoff + Verlet skin), compacted once per build
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairDevice = pairDevice;
  settings.pruneSkin = 0.0;
  settings.deviceMesh = false;
  settings.deviceBonded = false;
  expectKernelAgreesWithScalar(settings,
                               {.vdw = 1e-6, .charge = 1e-4, .total = 1e-5, .gradient = 1e-5, .pressure = 1e-5});
}

TEST_P(SpatialDecompositionDevice, engine_device_mesh_and_molecular_terms_agree_with_double_rigid_water)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // the complete device step: pairs, PPPM (fixed-point spreading, single-precision FFT and influence function,
  // gather interpolation) and the molecular terms (self + exclusion without their cancellation, virial correction).
  // Measured: Fourier energy 1e-6, self + exclusion sum 2e-7, total energy 3.4e-6, gradient rms 2.5e-6, pressure
  // 1e-6 relative.
  SpatialDecompositionSettings settings = settingsFor(1);
  settings.pairDevice = pairDevice;
  expectKernelAgreesWithScalar(settings, {.vdw = 1e-6,
                                          .charge = 1e-4,
                                          .total = 1e-5,
                                          .gradient = 1e-5,
                                          .pressure = 1e-5,
                                          .fourier = 1e-5,
                                          .correction = 1e-5});
}

TEST_P(SpatialDecompositionDevice, engine_device_pair_kernel_small_grid_rigid_water)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // cutoff + skin = half the box: the device grid has 2 cells per axis, every neighbour cell is reached through
  // several stencil offsets and the list build takes the minimum image (the outer list then holds every pair)
  SpatialDecompositionSettings settings = settingsFor(1, 6.0);
  settings.pairDevice = pairDevice;
  expectKernelAgreesWithScalar(settings, {.vdw = 1e-6,
                                          .charge = 1e-4,
                                          .total = 1e-5,
                                          .gradient = 1e-5,
                                          .pressure = 1e-5,
                                          .fourier = 1e-5,
                                          .correction = 1e-5});
}

// A Nyquist component of an even mesh stands for +K/2 and -K/2 alike. In a triclinic cell the two wave vectors
// differ in length, and the conjugate pairs on the self-conjugate planes of the half spectrum (m_z = 0 and
// m_z = K_z / 2, with (m_x, m_y) against (-m_x, -m_y)) would get two values of the influence function, so that the
// spectrum is no longer Hermitian after the multiplication. The influence function must be the same on both members.
TEST(spatial_decomposition, pppm_influence_function_is_hermitian_on_the_nyquist_planes_of_a_triclinic_cell)
{
  const SimulationBox box(30.0, 31.0, 29.0, 100.0 * (std::numbers::pi / 180.0), 95.0 * (std::numbers::pi / 180.0),
                          75.0 * (std::numbers::pi / 180.0));
  PPPM pppm;
  pppm.initialize(box, 0.32, 1.875, 5, 1, Units::CoulombicConversionFactor);
  const int3 mesh = pppm.meshSize();
  ASSERT_EQ(mesh.x % 2, 0);
  ASSERT_EQ(mesh.y % 2, 0);
  ASSERT_EQ(mesh.z % 2, 0);
  const std::size_t Kx = static_cast<std::size_t>(mesh.x), Ky = static_cast<std::size_t>(mesh.y),
                    Kz = static_cast<std::size_t>(mesh.z);
  std::size_t checked = 0;
  for (std::size_t mx = 0; mx < Kx; ++mx)
  {
    for (std::size_t my = 0; my < Ky; ++my)
    {
      const std::size_t cx = (Kx - mx) % Kx, cy = (Ky - my) % Ky;
      // the Nyquist plane of the halved axis
      // equal up to the rounding of the B-spline moduli at m and K - m
      const double a = pppm.influenceAt(mx, my, Kz / 2), b = pppm.influenceAt(cx, cy, Kz / 2);
      EXPECT_NEAR(a, b, 1e-12 * std::abs(a)) << mx << " " << my;
      // the Nyquist lines of the other two axes on the plane m_z = 0
      if (mx == Kx / 2 || my == Ky / 2)
      {
        const double c = pppm.influenceAt(mx, my, 0), d = pppm.influenceAt(cx, cy, 0);
        EXPECT_NEAR(c, d, 1e-12 * std::abs(c)) << mx << " " << my;
        ++checked;
      }
    }
  }
  EXPECT_GT(checked, 0uz);
}

TEST(spatial_decomposition, engine_matches_exact_ewald_flexible_chains_triclinic)
{
  ForceField forceField = ForceField(
      {{"CH2", false, 14.02658, 0.0, 0.0, 8, false}, {"O", false, 15.9994, 0.0, 0.0, 8, false}},
      {{56.0, 3.96}, {80.0, 3.1}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(14, 14, 14);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 196;

  ConnectivityTable connectivityTable(3);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;

  Potentials::IntraMolecularPotentials intraMolecularPotentials{};
  intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                                    BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.43})};
  intraMolecularPotentials.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0})};

  Component chain = Component(
      forceField, "chain", 500.0, 4871800.0, 0.0993,
      {Atom({0.0, 0.0, 0.0}, 0.3, 1.0, 0, 0, 0, false, false), Atom({1.54, 0.0, 0.0}, 0.2, 1.0, 0, 0, 0, false, false),
       Atom({2.1, 1.3, 0.0}, -0.5, 1.0, 0, 1, 0, false, false)},
      connectivityTable, intraMolecularPotentials, 5, 21);

  const SimulationBox box(30.0, 31.0, 29.0, 100.0 * (std::numbers::pi / 180.0), 95.0 * (std::numbers::pi / 180.0),
                          75.0 * (std::numbers::pi / 180.0));
  System system = System(forceField, box, false, 300.0, 1e5, 1.0, {}, {chain}, {}, {300}, 5);
  RandomNumber random(3);
  randomizeConfiguration(system, random);

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  const double3x3 referencePressure = system.computeMolecularPressure().second;
  EXPECT_NE(reference.bond, 0.0);
  EXPECT_NE(reference.bend, 0.0);

  SpatialDecompositionForceEngine serial(settingsFor(1, 1.5, 0.5));
  serial.initialize(system);
  const RunningEnergy energy = serial.computeGradients(system, true);
  const std::vector<double3> serialGradient = gradientsOf(system);

  EXPECT_NEAR(energy.bond, reference.bond, 1e-10 * std::abs(reference.bond));
  EXPECT_NEAR(energy.bend, reference.bend, 1e-10 * std::abs(reference.bend));
  EXPECT_NEAR(energy.moleculeMoleculeVDW, reference.moleculeMoleculeVDW,
              1e-8 * std::abs(reference.moleculeMoleculeVDW));
  EXPECT_NEAR(energy.moleculeMoleculeCharge, reference.moleculeMoleculeCharge,
              1e-8 * std::abs(reference.moleculeMoleculeCharge));
  EXPECT_NEAR(energy.ewald_fourier, reference.ewald_fourier, 1e-5 * std::abs(reference.ewald_fourier));
  EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()));
  EXPECT_LT(rmsDifference(serialGradient, referenceGradient), 1e-4 * rmsNorm(referenceGradient));
  EXPECT_LT(maxAbsDifference(serial.molecularPressureTensor(), referencePressure), 1e-4 * maxAbs(referencePressure));

  for (std::size_t threads : {2uz, 4uz, 8uz})
  {
    SpatialDecompositionForceEngine parallel(settingsFor(threads, 1.5, 0.5));
    parallel.initialize(system);
    const RunningEnergy parallelEnergy = parallel.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    EXPECT_NEAR(parallelEnergy.potentialEnergy(), energy.potentialEnergy(), 1e-9 * std::abs(energy.potentialEnergy()));
    EXPECT_NEAR(parallelEnergy.bond, energy.bond, 1e-10 * std::abs(energy.bond));
    EXPECT_LT(rmsDifference(gradient, serialGradient), 1e-9 * rmsNorm(serialGradient)) << "threads " << threads;
    EXPECT_LT(maxAbsDifference(parallel.molecularPressureTensor(), serial.molecularPressureTensor()),
              1e-9 * maxAbs(serial.molecularPressureTensor()));
  }

  // the device pairs in the triclinic cell (general minimum image in the list build, pruning and pair kernel)
  for (const PairDevice pairDevice : {PairDevice::OpenCL, PairDevice::Metal, PairDevice::CUDA})
  {
    if (!DeviceStep::available(pairDevice)) continue;
    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = pairDevice;
    SpatialDecompositionForceEngine device(settings);
    device.initialize(system);
    const RunningEnergy deviceEnergy = device.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    // the random configuration overlaps: the VDW energy is ~1e9 and the per-lane single-precision accumulators
    // of the pair kernel round at ~100 per addition, so the backends differ from the host (and from each other,
    // by their contraction patterns) at the 1e-6 level
    EXPECT_NEAR(deviceEnergy.moleculeMoleculeVDW, energy.moleculeMoleculeVDW,
                5e-6 * std::abs(energy.moleculeMoleculeVDW));
    EXPECT_NEAR(deviceEnergy.potentialEnergy(), energy.potentialEnergy(), 1e-5 * std::abs(energy.potentialEnergy()));
    // the stiff bonds on the device: single precision of the positions relative to the molecule
    EXPECT_NEAR(deviceEnergy.bond, energy.bond, 1e-5 * std::abs(energy.bond));
    EXPECT_NEAR(deviceEnergy.bend, energy.bend, 1e-5 * std::abs(energy.bend));
    EXPECT_LT(rmsDifference(gradient, serialGradient), 1e-5 * rmsNorm(serialGradient));
    EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), serial.molecularPressureTensor()),
              1e-5 * maxAbs(serial.molecularPressureTensor()));
  }
}

namespace
{
/// A charged chain of 'numberOfBeads' beads with harmonic bonds and bends, TraPPE torsions, intramolecular
/// Lennard-Jones and Coulomb pairs (the first 1-4 pair scaled by 0.5, the other 1-4 pairs excluded, everything
/// beyond 1-4 at full strength) and, optionally, a bond-bond cross term (which the device kernels do not cover).
System makeChainSystem(bool withBondBond, RandomNumber& random, std::size_t numberOfBeads = 4)
{
  ForceField forceField = ForceField(
      {{"CH3", false, 15.03452, 0.0, 0.0, 6, false}, {"CH2", false, 14.02658, 0.0, 0.0, 6, false}},
      {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  // the 40 Angstrom box needs more wave vectors than the 30 Angstrom boxes above for a converged reference
  // (exp(-k^2 / 4 alpha^2) ~ 1e-5 at k = 2 pi 14 / 40 with alpha = 0.32, ~1e-10 at 20 wave vectors)
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;

  ConnectivityTable connectivityTable(numberOfBeads);
  for (std::size_t i = 0; i + 1 < numberOfBeads; ++i)
  {
    connectivityTable[i, i + 1] = true;
    connectivityTable[i + 1, i] = true;
  }
  Potentials::IntraMolecularPotentials potentials{};
  for (std::size_t i = 0; i + 1 < numberOfBeads; ++i)
  {
    potentials.bonds.push_back(BondPotential({i, i + 1}, BondType::Harmonic, {96500.0, 1.54}));
  }
  for (std::size_t i = 0; i + 2 < numberOfBeads; ++i)
  {
    potentials.bends.push_back(BendPotential({i, i + 1, i + 2}, BendType::Harmonic, {62500.0, 114.0}));
  }
  for (std::size_t i = 0; i + 3 < numberOfBeads; ++i)
  {
    potentials.torsions.push_back(
        TorsionPotential({i, i + 1, i + 2, i + 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}));
  }
  potentials.vanDerWaals = {VanDerWaalsPotential({0, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5)};
  potentials.coulombs = {CoulombPotential({0, 3}, CoulombType::Coulomb, 0.25, 0.25, 0.5)};
  if (withBondBond)
  {
    potentials.bondBonds = {BondBondPotential({0, 1, 2}, BondBondType::CFF, {5000.0, 1.54, 1.54})};
  }

  // an all-trans zig-zag in the xy-plane; the end beads are CH3 (+0.25), the inner beads CH2 (-0.25)
  std::vector<Atom> beads{};
  for (std::size_t i = 0; i < numberOfBeads; ++i)
  {
    const bool end = (i == 0 || i + 1 == numberOfBeads);
    const double x = 1.29 * static_cast<double>(i) - 0.645 * static_cast<double>(numberOfBeads - 1);
    const double y = (i % 2 == 0) ? -0.42 : 0.42;
    beads.push_back(Atom({x, y, 0.0}, end ? 0.25 : -0.25, 1.0, 0, end ? 0 : 1, 0, false, false));
  }
  Component chain =
      Component(forceField, "chain", 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  // 4 x 4 x 4 molecules on a lattice of about 10 Angstrom: no close contacts (the fallback test compares the
  // device pairs with the host pairs, so the pair energies must not be dominated by overlaps)
  System system = System(forceField, SimulationBox(40.0, 39.0, 41.0), false, 300.0, 1e5, 1.0, {}, {chain}, {}, {64}, 5);
  randomizeConfiguration(system, random);
  return system;
}

// A 4-bead chain (CH3-CH2-CH2-CH3, charged like makeChainSystem) in a gauche conformation (bonds 1.54 Angstrom,
// bends 114 degrees, torsion 70 degrees: away from the trans configuration where the torsion types that divide
// by sin(phi) are ill-conditioned) with the given intramolecular terms, 64 molecules on a lattice; for the
// comparison of the device term formulas with the host ones type by type.
System makeTermChainSystem(const Potentials::IntraMolecularPotentials& potentials, RandomNumber& random,
                           double torsionDegrees = 70.0)
{
  ForceField forceField = ForceField(
      {{"CH3", false, 15.03452, 0.0, 0.0, 6, false}, {"CH2", false, 14.02658, 0.0, 0.0, 6, false}},
      {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;

  ConnectivityTable connectivityTable(4);
  for (std::size_t i = 0; i + 1 < 4; ++i)
  {
    connectivityTable[i, i + 1] = true;
    connectivityTable[i + 1, i] = true;
  }

  // B at the origin, C along x, A in the xy-plane at the bend angle from BC, D at the bend angle from CB and
  // rotated by the torsion angle out of the plane (0 = cis)
  const double bond = 1.54;
  const double bend = 114.0 * Units::DegreesToRadians;
  const double torsion = torsionDegrees * Units::DegreesToRadians;
  const double3 positions[4] = {double3(bond * std::cos(bend), bond * std::sin(bend), 0.0), double3(0.0, 0.0, 0.0),
                                double3(bond, 0.0, 0.0),
                                double3(bond - bond * std::cos(bend), bond * std::sin(bend) * std::cos(torsion),
                                        bond * std::sin(bend) * std::sin(torsion))};
  std::vector<Atom> beads{};
  for (std::size_t i = 0; i < 4; ++i)
  {
    const bool end = (i == 0 || i == 3);
    beads.push_back(Atom(positions[i], end ? 0.25 : -0.25, 1.0, 0, end ? 0 : 1, 0, false, false));
  }
  Component chain =
      Component(forceField, "chain", 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  // the molecules are placed from the component geometry (randomizeConfiguration moves them) rather than grown:
  // the CBMC growth samples the bond lengths from the bond potential, which some of the tested types (a spring to
  // r = 0, the repulsive-only forms) never let converge
  std::vector<double3> initialPositions{};
  for (std::size_t m = 0; m < 64; ++m)
  {
    for (const double3& position : positions) initialPositions.push_back(position);
  }
  System system = System(forceField, SimulationBox(40.0, 39.0, 41.0), false, 300.0, 1e5, 1.0, {}, {chain},
                         {initialPositions}, {0}, 5);
  randomizeConfiguration(system, random);
  return system;
}

// A compact chain of n^3 beads on a boustrophedon path through an n x n x n lattice (3.8 Angstrom spacing, like a
// coarse-grained protein backbone), with harmonic bonds and bends, TraPPE torsions, alternating charges and the
// 1-4 pairs scaled by one half: a single molecule with far more atoms than the 256 of the old device slot packing.
System makeLatticeChainSystem(RandomNumber& random, std::size_t n, std::size_t numberOfMolecules)
{
  ForceField forceField = ForceField(
      {{"CH3", false, 15.03452, 0.0, 0.0, 6, false}, {"CH2", false, 14.02658, 0.0, 0.0, 6, false}},
      {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;

  const std::size_t numberOfBeads = n * n * n;
  ConnectivityTable connectivityTable(numberOfBeads);
  Potentials::IntraMolecularPotentials potentials{};
  for (std::size_t i = 0; i + 1 < numberOfBeads; ++i)
  {
    connectivityTable[i, i + 1] = true;
    connectivityTable[i + 1, i] = true;
    potentials.bonds.push_back(BondPotential({i, i + 1}, BondType::Harmonic, {96500.0, 3.8}));
  }
  for (std::size_t i = 0; i + 2 < numberOfBeads; ++i)
  {
    potentials.bends.push_back(BendPotential({i, i + 1, i + 2}, BendType::Harmonic, {62500.0, 100.0}));
  }
  for (std::size_t i = 0; i + 3 < numberOfBeads; ++i)
  {
    potentials.torsions.push_back(
        TorsionPotential({i, i + 1, i + 2, i + 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}));
    // the 1-4 pairs at half strength (the component's default 1-4 scaling is zero)
    potentials.vanDerWaals.push_back(
        VanDerWaalsPotential({i, i + 3}, VDWParameters::Type::LennardJones, {46.0, 3.95}, 0.5));
    potentials.coulombs.push_back(CoulombPotential({i, i + 3}, CoulombType::Coulomb, 0.25, 0.25, 0.5));
  }

  std::vector<Atom> beads{};
  const double spacing = 3.8;
  const double offset = 0.5 * spacing * static_cast<double>(n - 1);
  for (std::size_t z = 0; z < n; ++z)
  {
    for (std::size_t row = 0; row < n; ++row)
    {
      const std::size_t y = (z % 2 == 0) ? row : n - 1 - row;
      for (std::size_t column = 0; column < n; ++column)
      {
        const std::size_t x = ((z * n + row) % 2 == 0) ? column : n - 1 - column;
        const std::size_t i = beads.size();
        const bool end = (i == 0 || i + 1 == numberOfBeads);
        beads.push_back(Atom({spacing * static_cast<double>(x) - offset, spacing * static_cast<double>(y) - offset,
                              spacing * static_cast<double>(z) - offset},
                             (i % 2 == 0) ? 0.25 : -0.25, 1.0, 0, end ? 0 : 1, 0, false, false));
      }
    }
  }
  Component chain =
      Component(forceField, "lattice-chain", 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  // the molecules are inserted at the component geometry (a CBMC growth of a 343-bead chain would take minutes)
  // and placed by randomizeConfiguration
  std::vector<double3> positions{};
  for (std::size_t m = 0; m < numberOfMolecules; ++m)
  {
    for (const Atom& bead : beads) positions.push_back(bead.position);
  }
  System system = System(forceField, SimulationBox(40.0, 39.0, 41.0), false, 300.0, 1e5, 1.0, {}, {chain},
                         {positions}, {0}, 5);
  randomizeConfiguration(system, random);
  return system;
}
}  // namespace

// The same-molecule pairs of a flexible chain in the cell lists: a six-bead chain has excluded 1-2 / 1-3 pairs, a
// scaled 1-4 pair, excluded (scaling 0) 1-4 pairs and full-strength 1-5 / 1-6 pairs. The lists must hold exactly
// the full-strength same-molecule pairs within the list cutoff, and the engine (all host kernels) must reproduce
// the exact (all-pairs Ewald) energies, gradients and molecular pressure.
TEST(spatial_decomposition, cell_list_lists_the_non_excluded_same_molecule_pairs)
{
  RandomNumber random(17);
  System system = makeChainSystem(false, random, 6);
  const Component& chain = system.components[0];
  ASSERT_EQ(chain.intraMolecularPotentials.exclusions.pairs.size(), 9uz);       // 5 bonds + 4 bends
  ASSERT_EQ(chain.intraMolecularPotentials.exclusions.scaledPairs.size(), 3uz);  // the 1-4 pairs
  EXPECT_TRUE(chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(0, 3));
  EXPECT_TRUE(chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(1, 4));
  EXPECT_FALSE(chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(0, 4));
  EXPECT_FALSE(chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(0, 5));
  EXPECT_FALSE(chain.intraMolecularPotentials.exclusions.isExcluded(0, 3));

  const SimulationBox& box = system.simulationBox;
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  const double cutoff = 9.0, skin = 1.5;
  const double listCutoffSquared = (cutoff + skin) * (cutoff + skin);
  for (std::size_t threads : {1uz, 4uz})
  {
    CellList cellList;
    cellList.setup(box, cutoff, skin, threads, std::nullopt);
    cellList.bin(box, atoms, system.components);
    for (std::size_t d = 0; d < threads; ++d) cellList.buildLists(d, box);

    std::set<std::pair<std::uint32_t, std::uint32_t>> sameMolecule;
    for (std::size_t d = 0; d < threads; ++d)
    {
      const CellList::DomainLists& domain = cellList.domains[d];
      const std::size_t owned = domain.ownedAtoms.size();
      for (std::size_t k = 0; k < owned; ++k)
      {
        const std::uint32_t i = cellList.sortedToOriginal[domain.ownedAtoms[k]];
        for (std::uint32_t n = domain.neighbourStart[k]; n < domain.neighbourStart[k + 1]; ++n)
        {
          const std::uint32_t local = domain.neighbourList[n];
          const std::uint32_t sortedJ = local < owned ? domain.ownedAtoms[local] : domain.imageAtom[local - owned];
          const std::uint32_t j = cellList.sortedToOriginal[sortedJ];
          if (atoms[i].moleculeId != atoms[j].moleculeId) continue;
          EXPECT_TRUE(sameMolecule.insert({std::min(i, j), std::max(i, j)}).second);
        }
      }
    }

    std::set<std::pair<std::uint32_t, std::uint32_t>> expected;
    for (const Molecule& molecule : system.moleculeData)
    {
      for (std::uint32_t a = 0; a < molecule.numberOfAtoms; ++a)
      {
        for (std::uint32_t b = a + 1; b < molecule.numberOfAtoms; ++b)
        {
          if (chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(a, b)) continue;
          const std::uint32_t i = static_cast<std::uint32_t>(molecule.atomIndex) + a;
          const std::uint32_t j = static_cast<std::uint32_t>(molecule.atomIndex) + b;
          const double3 dr = box.applyPeriodicBoundaryConditions(atoms[i].position - atoms[j].position);
          if (double3::dot(dr, dr) < listCutoffSquared) expected.insert({i, j});
        }
      }
    }
    EXPECT_EQ(expected.size(), 3uz * system.moleculeData.size());  // (0,4), (1,5), (0,5) per chain
    EXPECT_EQ(sameMolecule, expected) << "threads " << threads;

    // without components: no same-molecule pair at all
    CellList plain;
    plain.setup(box, cutoff, skin, threads, std::nullopt);
    plain.bin(box, atoms);
    for (std::size_t d = 0; d < threads; ++d) plain.buildLists(d, box);
    EXPECT_EQ(plain.totalPairs() + expected.size(), cellList.totalPairs());
  }
}

TEST(spatial_decomposition, engine_matches_exact_ewald_long_flexible_chains)
{
  RandomNumber random(19);
  System system = makeChainSystem(false, random, 6);

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  const double3x3 referencePressure = system.computeMolecularPressure().second;
  EXPECT_NE(reference.intraVDW, 0.0);
  EXPECT_NE(reference.intraCoul, 0.0);
  EXPECT_NE(reference.torsion, 0.0);

  // scalar double, cluster double, cluster mixed
  std::vector<SpatialDecompositionSettings> candidates;
  for (std::size_t threads : {1uz, 4uz})
  {
    candidates.push_back(settingsFor(threads, 1.5, 0.5));
    SpatialDecompositionSettings cluster = settingsFor(threads, 1.5, 0.5);
    cluster.clusterKernelForDouble = true;
    candidates.push_back(cluster);
    SpatialDecompositionSettings mixed = settingsFor(threads, 1.5, 0.5);
    mixed.pairPrecision = PairPrecision::Mixed;
    candidates.push_back(mixed);
  }
  for (const SpatialDecompositionSettings& settings : candidates)
  {
    const bool mixed = settings.pairPrecision == PairPrecision::Mixed;
    const double tolerance = mixed ? 1e-5 : 1e-8;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    const std::string label = std::format("threads {} cluster {} mixed {}", settings.numberOfThreads,
                                          settings.clusterKernelForDouble, mixed);

    // the engine evaluates the unscaled same-molecule pairs in its pair loops (booked with the molecule-molecule
    // pairs); only the scaled 1-4 pairs stay in the intramolecular slots
    EXPECT_NEAR(energy.intraVDW + energy.moleculeMoleculeVDW, reference.intraVDW + reference.moleculeMoleculeVDW,
                tolerance * std::abs(reference.intraVDW + reference.moleculeMoleculeVDW))
        << label;
    EXPECT_NEAR(energy.intraCoul + energy.moleculeMoleculeCharge,
                reference.intraCoul + reference.moleculeMoleculeCharge,
                tolerance * std::abs(reference.intraCoul + reference.moleculeMoleculeCharge))
        << label;
    EXPECT_NE(energy.intraVDW, 0.0) << label;
    EXPECT_NE(energy.intraVDW, reference.intraVDW) << label;
    EXPECT_NEAR(energy.bond, reference.bond, 1e-10 * std::abs(reference.bond)) << label;
    EXPECT_NEAR(energy.torsion, reference.torsion, 1e-10 * std::abs(reference.torsion)) << label;
    EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()))
        << label;
    EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-4 * rmsNorm(referenceGradient)) << label;
    EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), referencePressure), 1e-4 * maxAbs(referencePressure))
        << label;
  }
}

TEST_P(SpatialDecompositionDevice, engine_device_molecular_terms_with_torsions)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(11);
  System system = makeChainSystem(false, random);

  // the same device pair kernel and mesh, with the molecular terms (bonds, bends, torsions, exclusions, virial
  // correction) on the host (double) and on the device (single precision, positions relative to the molecule)
  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  EXPECT_TRUE(host.usesDeviceMesh());
  EXPECT_FALSE(host.usesDeviceBonded());
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);
  EXPECT_NE(hostEnergy.torsion, 0.0);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  EXPECT_TRUE(device.usesDeviceMesh());
  EXPECT_TRUE(device.usesDeviceBonded());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_NEAR(energy.bond, hostEnergy.bond, 1e-5 * std::abs(hostEnergy.bond));
  EXPECT_NEAR(energy.bend, hostEnergy.bend, 1e-5 * std::abs(hostEnergy.bend));
  EXPECT_NEAR(energy.torsion, hostEnergy.torsion, 1e-5 * std::abs(hostEnergy.torsion));
  EXPECT_NE(hostEnergy.intraVDW, 0.0);
  EXPECT_NE(hostEnergy.intraCoul, 0.0);
  EXPECT_NEAR(energy.intraVDW, hostEnergy.intraVDW, 1e-5 * std::abs(hostEnergy.intraVDW));
  EXPECT_NEAR(energy.intraCoul, hostEnergy.intraCoul, 1e-5 * std::abs(hostEnergy.intraCoul));
  EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, hostEnergy.ewald_self + hostEnergy.ewald_exclusion,
              1e-5 * std::abs(hostEnergy.ewald_self + hostEnergy.ewald_exclusion));
  EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()));

  // deterministic: the same configuration evaluates to the same bits (fixed-point spreading, fixed reductions)
  const double3x3 pressure = device.molecularPressureTensor();
  const RunningEnergy again = device.computeGradients(system, true);
  EXPECT_EQ(again.potentialEnergy(), energy.potentialEnergy());
  EXPECT_EQ(again.ewald_fourier, energy.ewald_fourier);
  EXPECT_EQ(again.torsion, energy.torsion);
  EXPECT_EQ(rmsDifference(gradientsOf(system), gradient), 0.0);
  EXPECT_EQ(maxAbsDifference(device.molecularPressureTensor(), pressure), 0.0);
}

// Every bond, bend and torsion type the device term functions implement (bondTerm, bendTerm, torsionTerm of
// bonded_kernel_source.cpp, transcribed from the potentialEnergyGradientStrain functions), one type at a time
// against the host evaluation of the same system: the energy of the term kind, the gradients and the pressure.
// The parameters (in the input units of the potentials: K, Angstrom, degrees) put the equilibrium geometry away
// from the chain's conformation so that every term carries a force, and make the terms stiff enough that an
// error in one of them exceeds the single-precision noise of the whole gradient.
TEST_P(SpatialDecompositionDevice, engine_device_molecular_terms_every_bond_bend_and_torsion_type)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  struct Case
  {
    std::string label;
    BondType bond{BondType::Harmonic};
    std::vector<double> bondParameters{96500.0, 1.50};
    BendType bend{BendType::Harmonic};
    std::vector<double> bendParameters{62500.0, 110.0};
    TorsionType torsion{TorsionType::TraPPE};
    std::vector<double> torsionParameters{0.0, 355.03, -68.19, 791.32};
  };
  std::vector<Case> cases;
  auto bondCase = [&](std::string label, BondType type, std::vector<double> parameters)
  {
    Case c;
    c.label = "bond " + std::move(label);
    c.bond = type;
    c.bondParameters = std::move(parameters);
    cases.push_back(std::move(c));
  };
  auto bendCase = [&](std::string label, BendType type, std::vector<double> parameters)
  {
    Case c;
    c.label = "bend " + std::move(label);
    c.bend = type;
    c.bendParameters = std::move(parameters);
    cases.push_back(std::move(c));
  };
  auto torsionCase = [&](std::string label, TorsionType type, std::vector<double> parameters)
  {
    Case c;
    c.label = "torsion " + std::move(label);
    c.torsion = type;
    c.torsionParameters = std::move(parameters);
    cases.push_back(std::move(c));
  };

  // bonds: r about 1.54 +/- 0.1 Angstrom
  bondCase("Harmonic", BondType::Harmonic, {96500.0, 1.50});
  bondCase("CoreShellSpring", BondType::CoreShellSpring, {20000.0});
  bondCase("Morse", BondType::Morse, {40000.0, 1.8, 1.50});
  bondCase("LJ_12_6", BondType::LJ_12_6, {1.0e6, 1.0e5});
  bondCase("LennardJones", BondType::LennardJones, {5000.0, 1.40});
  bondCase("Buckingham", BondType::Buckingham, {1.0e6, 3.0, 1.0e4});
  // the restraint width 0.03 Angstrom: the displaced bonds fall on both sides of it
  bondCase("RestrainedHarmonic", BondType::RestrainedHarmonic, {96500.0, 1.50, 0.03});
  bondCase("Quartic", BondType::Quartic, {96500.0, 1.50, -50000.0, 80000.0});
  bondCase("CFF_Quartic", BondType::CFF_Quartic, {48000.0, 1.50, -30000.0, 40000.0});
  bondCase("MM3", BondType::MM3, {4.5, 1.50});

  // bends: theta about 114 +/- a few degrees
  bendCase("Harmonic", BendType::Harmonic, {62500.0, 110.0});
  bendCase("CoreShell", BendType::CoreShell, {62500.0, 110.0});
  bendCase("Quartic", BendType::Quartic, {62500.0, 110.0, -20000.0, 30000.0});
  bendCase("CFF_Quartic", BendType::CFF_Quartic, {31000.0, 110.0, -10000.0, 15000.0});
  bendCase("HarmonicCosine", BendType::HarmonicCosine, {62500.0, 110.0});
  bendCase("Cosine", BendType::Cosine, {5000.0, 3.0, 30.0});
  bendCase("Tafipolsky", BendType::Tafipolsky, {5000.0});
  bendCase("MM3", BendType::MM3, {2.0, 110.0});

  // torsions: phi about 70 +/- a few degrees
  torsionCase("Harmonic", TorsionType::Harmonic, {5000.0, 60.0});
  torsionCase("HarmonicCosine", TorsionType::HarmonicCosine, {5000.0, 60.0});
  torsionCase("ThreeCosine", TorsionType::ThreeCosine, {300.0, 400.0, 500.0});
  torsionCase("RyckaertBellemans", TorsionType::RyckaertBellemans, {1000.0, 300.0, -400.0, 500.0, -600.0, 700.0});
  torsionCase("TraPPE", TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32});
  torsionCase("TraPPE_Extended", TorsionType::TraPPE_Extended, {100.0, 200.0, -300.0, 400.0, -500.0});
  torsionCase("ModifiedTraPPE", TorsionType::ModifiedTraPPE, {0.0, 355.03, -68.19, 791.32, 20.0});
  torsionCase("CVFF", TorsionType::CVFF, {500.0, 3.0, 30.0});
  torsionCase("CFF", TorsionType::CFF, {300.0, 400.0, 500.0});
  torsionCase("CFF2", TorsionType::CFF2, {300.0, 400.0, 500.0});
  torsionCase("OPLS", TorsionType::OPLS, {100.0, 355.03, -68.19, 791.32});
  torsionCase("MM3", TorsionType::MM3, {0.5, 0.3, 0.8});
  torsionCase("FourierSeries", TorsionType::FourierSeries, {100.0, 200.0, 300.0, 400.0, 500.0, 600.0});
  torsionCase("FourierSeries2", TorsionType::FourierSeries2, {100.0, 200.0, 300.0, 400.0, 500.0, 600.0});
  torsionCase("Polynomial", TorsionType::Polynomial, {100.0, 200.0, 300.0, 400.0, 500.0, 600.0});

  for (const Case& c : cases)
  {
    Potentials::IntraMolecularPotentials potentials{};
    for (std::size_t i = 0; i < 3; ++i) potentials.bonds.push_back(BondPotential({i, i + 1}, c.bond, c.bondParameters));
    for (std::size_t i = 0; i < 2; ++i)
    {
      potentials.bends.push_back(BendPotential({i, i + 1, i + 2}, c.bend, c.bendParameters));
    }
    potentials.torsions.push_back(TorsionPotential({0, 1, 2, 3}, c.torsion, c.torsionParameters));
    potentials.vanDerWaals = {VanDerWaalsPotential({0, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5)};
    potentials.coulombs = {CoulombPotential({0, 3}, CoulombType::Coulomb, 0.25, 0.25, 0.5)};
    RandomNumber random(23);
    System system = makeTermChainSystem(potentials, random);

    SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
    hostSettings.pairDevice = pairDevice;
    hostSettings.deviceBonded = false;
    SpatialDecompositionForceEngine host(hostSettings);
    host.initialize(system);
    ASSERT_FALSE(host.usesDeviceBonded()) << c.label;
    const RunningEnergy hostEnergy = host.computeGradients(system, true);
    const std::vector<double3> hostGradient = gradientsOf(system);
    EXPECT_NE(hostEnergy.bond, 0.0) << c.label;
    EXPECT_NE(hostEnergy.bend, 0.0) << c.label;
    EXPECT_NE(hostEnergy.torsion, 0.0) << c.label;

    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = pairDevice;
    SpatialDecompositionForceEngine device(settings);
    device.initialize(system);
    ASSERT_TRUE(device.usesDeviceBonded()) << c.label;
    const RunningEnergy energy = device.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);

    EXPECT_NEAR(energy.bond, hostEnergy.bond, 2e-5 * std::abs(hostEnergy.bond)) << c.label;
    EXPECT_NEAR(energy.bend, hostEnergy.bend, 2e-5 * std::abs(hostEnergy.bend)) << c.label;
    EXPECT_NEAR(energy.torsion, hostEnergy.torsion, 2e-5 * std::abs(hostEnergy.torsion)) << c.label;
    EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 2e-5 * std::abs(hostEnergy.potentialEnergy()))
        << c.label;
    EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient)) << c.label;
    EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
              1e-5 * maxAbs(host.molecularPressureTensor()))
        << c.label;
  }
}

// Torsions written in phi (Harmonic, ModifiedTraPPE, CVFF) within 0.01 degrees of cis and of trans, where in single
// precision cos(phi) rounds to +-1: the device divided dU/dphi by a sin(phi) clamped to 1e-8 while the geometric
// factor still carried the true sin(phi), and the forces came out up to 34,500 times too large. phi from atan2 and
// the gradient from dphi/dx agree with the host. TraPPE also tests the small 1 + cos(phi) energy near trans.
TEST_P(SpatialDecompositionDevice, engine_device_torsions_in_phi_near_cis_and_trans)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  const std::vector<std::pair<TorsionType, std::vector<double>>> torsions{
      {TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}},
      {TorsionType::Harmonic, {5000.0, 30.0}},
      {TorsionType::ModifiedTraPPE, {0.0, 355.03, -68.19, 791.32, 20.0}},
      {TorsionType::CVFF, {500.0, 3.0, 30.0}}};
  for (const double torsionDegrees : {0.01, 179.99})
  {
    for (const auto& [type, parameters] : torsions)
    {
      Potentials::IntraMolecularPotentials potentials{};
      for (std::size_t i = 0; i < 3; ++i)
        potentials.bonds.push_back(BondPotential({i, i + 1}, BondType::Harmonic, {96500.0, 1.54}));
      for (std::size_t i = 0; i < 2; ++i)
        potentials.bends.push_back(BendPotential({i, i + 1, i + 2}, BendType::Harmonic, {62500.0, 114.0}));
      potentials.torsions.push_back(TorsionPotential({0, 1, 2, 3}, type, parameters));
      RandomNumber random(29);
      System system = makeTermChainSystem(potentials, random, torsionDegrees);

      SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
      hostSettings.pairDevice = pairDevice;
      hostSettings.deviceBonded = false;
      SpatialDecompositionForceEngine host(hostSettings);
      host.initialize(system);
      const RunningEnergy hostEnergy = host.computeGradients(system, true);
      const std::vector<double3> hostGradient = gradientsOf(system);

      SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
      settings.pairDevice = pairDevice;
      SpatialDecompositionForceEngine device(settings);
      device.initialize(system);
      ASSERT_TRUE(device.usesDeviceBonded());
      const RunningEnergy energy = device.computeGradients(system, true);
      const std::vector<double3> gradient = gradientsOf(system);

      const std::string label = std::format("type {} at {} degrees", static_cast<int>(type), torsionDegrees);
      EXPECT_NEAR(energy.torsion, hostEnergy.torsion, 1e-4 * std::abs(hostEnergy.torsion) + 1e-3) << label;
      EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-4 * rmsNorm(hostGradient)) << label;
    }
  }
}

// A core and its shell (CoreShellSpring) on top of each other or 1e-3 A apart: the Ewald exclusion of the charged
// pair, erf(alpha r)/r and its force factor, divided 0 by 0 at r = 0 and cancelled catastrophically in single
// precision near it. The host (double) and the device bonded kernel agree and are finite.
TEST_P(SpatialDecompositionDevice, engine_device_core_shell_exclusion_at_and_near_zero_separation)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  Potentials::IntraMolecularPotentials potentials{};
  potentials.bonds.push_back(BondPotential({0, 1}, BondType::CoreShellSpring, {20000.0}));
  potentials.bonds.push_back(BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.50}));
  potentials.bonds.push_back(BondPotential({2, 3}, BondType::Harmonic, {96500.0, 1.50}));
  for (const double separation : {0.0, 1.0e-3})
  {
    RandomNumber random(23);
    System system = makeTermChainSystem(potentials, random);
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    for (std::size_t m = 0; m < system.moleculeData.size(); ++m)
    {
      atoms[4 * m + 1].position = atoms[4 * m].position + double3(separation, 0.0, 0.0);
    }

    SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
    hostSettings.pairDevice = pairDevice;
    hostSettings.deviceBonded = false;
    SpatialDecompositionForceEngine host(hostSettings);
    host.initialize(system);
    const RunningEnergy hostEnergy = host.computeGradients(system, true);
    const std::vector<double3> hostGradient = gradientsOf(system);
    ASSERT_EQ(std::to_string(hostEnergy.potentialEnergy()).find("nan"), std::string::npos) << separation;
    ASSERT_EQ(std::to_string(rmsNorm(hostGradient)).find("nan"), std::string::npos) << separation;

    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = pairDevice;
    SpatialDecompositionForceEngine device(settings);
    device.initialize(system);
    ASSERT_TRUE(device.usesDeviceBonded());
    const RunningEnergy energy = device.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, hostEnergy.ewald_self + hostEnergy.ewald_exclusion,
                1e-5 * std::abs(hostEnergy.ewald_self + hostEnergy.ewald_exclusion))
        << separation;
    EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 2e-5 * std::abs(hostEnergy.potentialEnergy()))
        << separation;
    EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient)) << separation;
  }
}

// The device bonded kernel holds the cutoffs of its 1-4 pairs and bakes the shift of every pair at the cutoff into
// its topology. A lowered Lennard-Jones cutoff (an automatic cutoff following the box, which re-derives the shifts)
// must reach both, as it reaches the pair kernel: compared with an engine prepared at the lower cutoff.
TEST_P(SpatialDecompositionDevice, engine_device_bonded_terms_follow_a_cutoff_change)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(13);
  System system = makeChainSystem(false, random, 6);
  system.forceField.setTruncationMethod(ForceField::TruncationMethod::Shifted, 9.0);
  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  ASSERT_TRUE(engine.usesDeviceBonded());
  const RunningEnergy before = engine.computeGradients(system, true);

  // the cutoff drops from 9 to 7 A and the shifts follow it, as on a barostat step with automatic cutoffs
  system.forceField.cutOffMoleculeVDW = 7.0;
  system.forceField.preComputePotentialShift();
  const RunningEnergy changed = engine.computeGradients(system, true);
  const std::vector<double3> changedGradient = gradientsOf(system);

  SpatialDecompositionForceEngine fresh(settings);
  fresh.initialize(system);
  ASSERT_TRUE(fresh.usesDeviceBonded());
  const RunningEnergy expected = fresh.computeGradients(system, true);
  const std::vector<double3> expectedGradient = gradientsOf(system);

  // the shifted 1-4 pairs change with the cutoff by far more than the tolerance
  EXPECT_GT(std::abs(expected.intraVDW - before.intraVDW), 1e-4 * std::abs(expected.intraVDW));
  EXPECT_NEAR(changed.intraVDW, expected.intraVDW, 1e-5 * std::abs(expected.intraVDW));
  EXPECT_NEAR(changed.potentialEnergy(), expected.potentialEnergy(), 1e-5 * std::abs(expected.potentialEnergy()));
  EXPECT_LT(rmsDifference(changedGradient, expectedGradient), 1e-5 * rmsNorm(expectedGradient));
}

// The mesh on the host next to the bonded terms on the device (DeviceMesh false, DeviceBonded true): the device
// forces are complete except for the mesh gradients, which the scatter phase used to skip together with their
// atomic-to-molecular virial correction (the centers of mass of which the host bonded work, not run, stores).
// Compared with the engine on the host; molecules on a lattice, so that the mesh is a large part of the forces.
TEST_P(SpatialDecompositionDevice, engine_device_bonded_terms_with_the_mesh_on_the_host_match_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(13);
  System system = makeChainSystem(false, random, 6);
  SpatialDecompositionForceEngine host(settingsFor(4, 1.5, 0.5));
  host.initialize(system);
  const RunningEnergy expected = host.computeGradients(system, true);
  const std::vector<double3> expectedGradient = gradientsOf(system);
  ASSERT_NE(expected.ewald_fourier, 0.0);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  settings.deviceMesh = false;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  ASSERT_FALSE(engine.usesDeviceMesh());
  ASSERT_TRUE(engine.usesDeviceBonded());
  const RunningEnergy energy = engine.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_NEAR(energy.potentialEnergy(), expected.potentialEnergy(), 1e-5 * std::abs(expected.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, expectedGradient), 1e-5 * rmsNorm(expectedGradient));
  EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()));
}

// Without the Fourier sum (Ewald real space only) a scaled 1-4 Coulomb pair is its scaled real-space term and there
// are no self or exclusion corrections, on the host. The device bonded terms must agree: they used to switch their
// Coulomb part off altogether, which dropped the 1-4 pairs.
TEST_P(SpatialDecompositionDevice, engine_device_bonded_terms_without_the_fourier_sum_match_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(13);
  System system = makeChainSystem(false, random, 6);
  system.forceField.omitEwaldFourier = true;
  ASSERT_TRUE(system.forceField.useCharge);
  ASSERT_FALSE(system.forceField.usesEwaldFourier());

  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  ASSERT_TRUE(device.usesDeviceBonded());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_NE(hostEnergy.intraCoul, 0.0);
  EXPECT_EQ(hostEnergy.ewald_self + hostEnergy.ewald_exclusion, 0.0);
  EXPECT_NEAR(energy.intraCoul, hostEnergy.intraCoul, 1e-5 * std::abs(hostEnergy.intraCoul));
  EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, 0.0, 1e-8);
  EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
}

// A scaled 1-4 pair beyond the switching distance follows the switch of the force field on the host. The device
// bonded terms evaluated it as plain shifted Lennard-Jones up to the cutoff, on the assumption that a 1-4 pair never
// reaches the switching distance, which a short one breaks.
TEST_P(SpatialDecompositionDevice, engine_device_bonded_terms_switch_the_scaled_pairs_as_the_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  for (const ForceField::TruncationMethod method :
       {ForceField::TruncationMethod::Switched, ForceField::TruncationMethod::ForceSwitched})
  {
    SCOPED_TRACE(method == ForceField::TruncationMethod::Switched ? "potential switch" : "force switch");
    RandomNumber random(13);
    System system = makeChainSystem(false, random, 6);
    // the switch starts at 3 A: the 1-4 pairs of the chain (about 2.5 to 3.9 A) reach into it
    system.forceField.setTruncationMethod(method, 3.0);

    SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
    hostSettings.pairDevice = pairDevice;
    hostSettings.deviceBonded = false;
    SpatialDecompositionForceEngine host(hostSettings);
    host.initialize(system);
    const RunningEnergy hostEnergy = host.computeGradients(system, true);
    const std::vector<double3> hostGradient = gradientsOf(system);

    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = pairDevice;
    SpatialDecompositionForceEngine device(settings);
    device.initialize(system);
    ASSERT_TRUE(device.usesDeviceBonded());
    const RunningEnergy energy = device.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);

    EXPECT_NE(hostEnergy.intraVDW, 0.0);
    EXPECT_NEAR(energy.intraVDW, hostEnergy.intraVDW, 1e-5 * std::abs(hostEnergy.intraVDW));
    EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()));
    EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
  }
}

TEST_P(SpatialDecompositionDevice, engine_device_molecular_terms_long_chain)
{
  // six beads: the device exclusion lists (1-2, 1-3), a scaled 1-4 pair, excluded 1-4 pairs (scaling 0) and
  // full-strength 1-5 / 1-6 Lennard-Jones and Coulomb pairs
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(13);
  System system = makeChainSystem(false, random, 6);
  ASSERT_EQ(system.components[0].intraMolecularPotentials.exclusions.pairs.size(), 9uz);
  ASSERT_EQ(system.components[0].intraMolecularPotentials.numberOfVanDerWaalsPairs(), 6uz);

  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  EXPECT_FALSE(host.usesDeviceBonded());
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  EXPECT_TRUE(device.usesDeviceBonded());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  // the scaled 1-4 pairs in the intramolecular slots, the full-strength same-molecule pairs with the
  // molecule-molecule pairs (device lists and host lists alike)
  EXPECT_NE(hostEnergy.intraVDW, 0.0);
  EXPECT_NE(hostEnergy.intraCoul, 0.0);
  EXPECT_NEAR(energy.intraVDW, hostEnergy.intraVDW, 1e-5 * std::abs(hostEnergy.intraVDW));
  EXPECT_NEAR(energy.intraCoul, hostEnergy.intraCoul, 1e-5 * std::abs(hostEnergy.intraCoul));
  EXPECT_NEAR(energy.moleculeMoleculeVDW, hostEnergy.moleculeMoleculeVDW,
              1e-5 * std::abs(hostEnergy.moleculeMoleculeVDW));
  EXPECT_NEAR(energy.moleculeMoleculeCharge, hostEnergy.moleculeMoleculeCharge,
              1e-5 * std::abs(hostEnergy.moleculeMoleculeCharge));
  EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, hostEnergy.ewald_self + hostEnergy.ewald_exclusion,
              1e-5 * std::abs(hostEnergy.ewald_self + hostEnergy.ewald_exclusion));
  EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()));

  // and against the exact all-pairs Ewald evaluation
  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-4 * rmsNorm(referenceGradient));
}

TEST_P(SpatialDecompositionDevice, engine_device_molecular_terms_large_molecules)
{
  // two 343-atom chains: the device bonded path has no molecule-size limit (slots find their molecule through
  // the slot's system atom), and the virial correction uses the per-molecule centers of the center kernel
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(23);
  System system = makeLatticeChainSystem(random, 7, 2);
  ASSERT_EQ(system.components[0].atoms.size(), 343uz);
  ASSERT_EQ(system.components[0].intraMolecularPotentials.exclusions.scaledPairs.size(), 340uz);

  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  EXPECT_FALSE(host.usesDeviceBonded());
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  EXPECT_TRUE(device.usesDeviceBonded());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_NE(hostEnergy.torsion, 0.0);
  EXPECT_NE(hostEnergy.intraVDW, 0.0);
  EXPECT_NE(hostEnergy.intraCoul, 0.0);
  EXPECT_NEAR(energy.bond, hostEnergy.bond, 1e-5 * std::abs(hostEnergy.bond));
  EXPECT_NEAR(energy.bend, hostEnergy.bend, 1e-5 * std::abs(hostEnergy.bend));
  EXPECT_NEAR(energy.torsion, hostEnergy.torsion, 1e-5 * std::abs(hostEnergy.torsion));
  EXPECT_NEAR(energy.intraVDW, hostEnergy.intraVDW, 1e-5 * std::abs(hostEnergy.intraVDW));
  EXPECT_NEAR(energy.intraCoul, hostEnergy.intraCoul, 1e-5 * std::abs(hostEnergy.intraCoul));
  EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, hostEnergy.ewald_self + hostEnergy.ewald_exclusion,
              1e-5 * std::abs(hostEnergy.ewald_self + hostEnergy.ewald_exclusion));
  EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient));
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()));

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-4 * rmsNorm(referenceGradient));
}

TEST(spatial_decomposition, bond_dipoles_use_split_molecular_virial_centers)
{
  RandomNumber random(29);
  System system = makeLatticeChainSystem(random, 7, 2);
  system.components[0].bondDipoles = {{0, 1, 0.32}, {341, 342, -0.19}};
  const auto reference = system.computeMolecularPressure().second;
  SpatialDecompositionForceEngine engine(settingsFor(3, 1.5, 0.5));
  engine.initialize(system);
  engine.computeGradients(system, true);
  EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), reference), 1e-4 * maxAbs(reference));
}

TEST(spatial_decomposition, engine_splits_large_molecules_over_threads)
{
  // two 343-atom chains (1700 atoms + terms each): the host bonded work slices them into atom ranges and term
  // ranges per kind, so that the energies, gradients and the molecular pressure come out the same for any
  // number of threads, and the same as the whole-molecule reference
  RandomNumber random(29);
  System system = makeLatticeChainSystem(random, 7, 2);
  ASSERT_EQ(system.components[0].atoms.size(), 343uz);

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  const double3x3 referencePressure = system.computeMolecularPressure().second;
  EXPECT_NE(reference.torsion, 0.0);
  EXPECT_NE(reference.intraVDW, 0.0);
  EXPECT_NE(reference.intraCoul, 0.0);
  EXPECT_NE(reference.ewald_exclusion, 0.0);

  std::optional<RunningEnergy> firstEnergy;
  std::vector<double3> firstGradient;
  double3x3 firstPressure{};
  for (std::size_t threads : {1uz, 3uz, 8uz})
  {
    SpatialDecompositionForceEngine engine(settingsFor(threads, 1.5, 0.5));
    engine.initialize(system);
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    const double3x3 pressure = engine.molecularPressureTensor();
    const std::string label = std::format("threads {}", threads);

    EXPECT_NEAR(energy.bond, reference.bond, 1e-10 * std::abs(reference.bond)) << label;
    EXPECT_NEAR(energy.bend, reference.bend, 1e-10 * std::abs(reference.bend)) << label;
    EXPECT_NEAR(energy.torsion, reference.torsion, 1e-10 * std::abs(reference.torsion)) << label;
    // the unscaled same-molecule pairs are booked with the molecule-molecule pairs by the engine
    EXPECT_NEAR(energy.intraVDW + energy.moleculeMoleculeVDW, reference.intraVDW + reference.moleculeMoleculeVDW,
                1e-8 * std::abs(reference.intraVDW + reference.moleculeMoleculeVDW))
        << label;
    EXPECT_NEAR(energy.intraCoul + energy.moleculeMoleculeCharge,
                reference.intraCoul + reference.moleculeMoleculeCharge,
                1e-8 * std::abs(reference.intraCoul + reference.moleculeMoleculeCharge))
        << label;
    EXPECT_NE(energy.intraVDW, 0.0) << label;
    EXPECT_NEAR(energy.ewald_self + energy.ewald_exclusion, reference.ewald_self + reference.ewald_exclusion,
                1e-10 * std::abs(reference.ewald_self + reference.ewald_exclusion))
        << label;
    EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 2e-5 * std::abs(reference.potentialEnergy()))
        << label;
    EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-4 * rmsNorm(referenceGradient)) << label;
    EXPECT_LT(maxAbsDifference(pressure, referencePressure), 1e-4 * maxAbs(referencePressure)) << label;

    // the same answer for every thread count (up to the summation order of the pair domains)
    if (!firstEnergy)
    {
      firstEnergy = energy;
      firstGradient = gradient;
      firstPressure = pressure;
    }
    else
    {
      EXPECT_NEAR(energy.potentialEnergy(), firstEnergy->potentialEnergy(),
                  1e-9 * std::abs(firstEnergy->potentialEnergy()))
          << label;
      EXPECT_LT(rmsDifference(gradient, firstGradient), 1e-9 * rmsNorm(firstGradient)) << label;
      EXPECT_LT(maxAbsDifference(pressure, firstPressure), 1e-9 * maxAbs(firstPressure)) << label;
    }
  }
}

TEST_P(SpatialDecompositionDevice, engine_device_molecular_terms_fall_back_to_the_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  RandomNumber random(11);
  System system = makeChainSystem(true, random);

  SpatialDecompositionForceEngine reference(settingsFor(4, 1.5, 0.5));
  reference.initialize(system);
  const RunningEnergy referenceEnergy = reference.computeGradients(system, true);
  const std::vector<double3> referenceGradient = gradientsOf(system);

  // the bond-bond cross term keeps the molecular terms on the host; the pairs and the mesh stay on the device
  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  EXPECT_TRUE(device.usesDeviceMesh());
  EXPECT_FALSE(device.usesDeviceBonded());
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  EXPECT_EQ(energy.bond, referenceEnergy.bond);
  EXPECT_EQ(energy.bend, referenceEnergy.bend);
  EXPECT_EQ(energy.torsion, referenceEnergy.torsion);
  EXPECT_EQ(energy.intraVDW, referenceEnergy.intraVDW);
  EXPECT_EQ(energy.bondBond, referenceEnergy.bondBond);
  EXPECT_NE(energy.bondBond, 0.0);
  EXPECT_NEAR(energy.potentialEnergy(), referenceEnergy.potentialEnergy(),
              1e-5 * std::abs(referenceEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-5 * rmsNorm(referenceGradient));
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), reference.molecularPressureTensor()),
            1e-5 * maxAbs(reference.molecularPressureTensor()));
}

TEST(spatial_decomposition, engine_matches_exact_damped_shifted_force)
{
  ForceField forceField = makeWaterForceField(ForceField::ChargeMethod::DampedShiftedForce);
  forceField.EwaldAlpha = 0.2;
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(5);
  randomizeConfiguration(system, random);

  const RunningEnergy reference = referenceGradients(system);
  const std::vector<double3> referenceGradient = gradientsOf(system);
  const double3x3 referencePressure = system.computeMolecularPressure().second;

  for (std::size_t threads : {1uz, 4uz})
  {
    SpatialDecompositionForceEngine engine(settingsFor(threads));
    engine.initialize(system);
    EXPECT_FALSE(engine.usesFastKernel());  // the shifted real-space electrostatics use the generic kernels
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    EXPECT_NEAR(energy.moleculeMoleculeCharge, reference.moleculeMoleculeCharge,
                1e-9 * std::abs(reference.moleculeMoleculeCharge));
    EXPECT_NEAR(energy.ewald_self, reference.ewald_self, 1e-10 * std::abs(reference.ewald_self));
    EXPECT_NEAR(energy.ewald_exclusion, reference.ewald_exclusion, 1e-9 * std::abs(reference.ewald_exclusion));
    EXPECT_NEAR(energy.ewald_fourier, 0.0, 1e-12);
    EXPECT_NEAR(energy.potentialEnergy(), reference.potentialEnergy(), 1e-9 * std::abs(reference.potentialEnergy()));
    EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-9 * rmsNorm(referenceGradient));
    EXPECT_LT(maxAbsDifference(engine.molecularPressureTensor(), referencePressure), 1e-8 * maxAbs(referencePressure));
  }
}

TEST(spatial_decomposition, engine_rejects_unsupported_systems)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {10}, 5);
  std::string reason;
  EXPECT_TRUE(SpatialDecompositionForceEngine::supports(system, reason)) << reason;

  system.hasExternalField = true;
  EXPECT_FALSE(SpatialDecompositionForceEngine::supports(system, reason));
  EXPECT_EQ(reason, "an external field");
  system.hasExternalField = false;

  system.forceField.omitInterInteractions = true;
  EXPECT_FALSE(SpatialDecompositionForceEngine::supports(system, reason));
  system.forceField.omitInterInteractions = false;

  // the fractional molecules of a reaction CFCMC move are not flagged on their components
  system.mc_moves_probabilities.setProbability(Move::Types::ReactionCFCMC, 1.0);
  EXPECT_FALSE(SpatialDecompositionForceEngine::supports(system, reason));
  EXPECT_EQ(reason, "fractional (reaction CFCMC) molecules");
  system.mc_moves_probabilities.setProbability(Move::Types::ReactionCFCMC, 0.0);
  system.numberOfFractionalMoleculesPerComponent[0] = 1;
  EXPECT_FALSE(SpatialDecompositionForceEngine::supports(system, reason));
  system.numberOfFractionalMoleculesPerComponent[0] = 0;
  EXPECT_TRUE(SpatialDecompositionForceEngine::supports(system, reason)) << reason;

  // too many threads for the box (30 A, list cutoff 10 A: at most 12 x 12 x 12 cells of a quarter cutoff)
  SpatialDecompositionForceEngine engine(settingsFor(2048, 1.0));
  EXPECT_THROW(engine.initialize(system), std::runtime_error);

  // skin too large for the minimum-image lists
  SpatialDecompositionForceEngine wide(settingsFor(1, 7.0));
  EXPECT_THROW(wide.initialize(system), std::runtime_error);
}

namespace
{
/// The host velocity-Verlet step of the MD driver with the engine forces (Nosé–Hoover at both ends when the
/// system has a thermostat).
RunningEnergy hostVelocityVerlet(System& system, SpatialDecompositionForceEngine& engine)
{
  const auto thermostat = [&]
  {
    if (!system.thermostat.has_value()) return;
    const double translational = Integrators::computeTranslationalKineticEnergy(
        system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
        system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
        system.spanOfGroupData(), system.spanOfFrameworkGroupData());
    const double rotational = Integrators::computeRotationalKineticEnergy(
        system.moleculeData, system.components, system.spanOfGroupData(), system.framework,
        system.spanOfFrameworkGroupData());
    const std::pair<double, double> scaling = system.thermostat->NoseHooverNVT(translational, rotational);
    Integrators::scaleVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                 system.components, scaling, system.framework, system.spanOfFrameworkDynamics(),
                                 system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  };
  thermostat();
  Integrators::updateVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                system.components, system.timeStep, system.framework, system.spanOfFrameworkAtoms(),
                                system.spanOfFrameworkDynamics(), &system.forceField, system.spanOfGroupData(),
                                system.spanOfFrameworkGroupData());
  Integrators::updatePositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                               system.components, system.timeStep, system.framework, system.spanOfFrameworkAtoms(),
                               system.spanOfFrameworkDynamics(), system.spanOfGroupData(),
                               system.spanOfFrameworkGroupData());
  Integrators::noSquishFreeRotorOrderTwo(system.moleculeData, system.components, system.timeStep,
                                         system.spanOfGroupData(), system.framework, system.spanOfFrameworkGroupData());
  Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components,
                                        system.spanOfGroupData(), system.framework, system.spanOfFrameworkAtoms(),
                                        system.spanOfFrameworkGroupData());
  RunningEnergy energies = engine.computeGradients(system, true);
  Integrators::updateCenterOfMassAndQuaternionGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.spanOfGroupData(), system.framework, system.spanOfFrameworkDynamics(), system.spanOfFrameworkGroupData());
  Integrators::updateVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                                system.components, system.timeStep, system.framework, system.spanOfFrameworkAtoms(),
                                system.spanOfFrameworkDynamics(), &system.forceField, system.spanOfGroupData(),
                                system.spanOfFrameworkGroupData());
  thermostat();
  energies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
      system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  energies.rotationalKineticEnergy =
      Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                  system.framework, system.spanOfFrameworkGroupData());
  if (system.thermostat.has_value()) energies.NoseHooverEnergy = system.thermostat->getEnergy();
  return energies;
}

/// Forces and molecular gradients of the start of an MD stage (the driver's recomputeGradients).
void startState(System& system, SpatialDecompositionForceEngine& engine)
{
  engine.computeGradients(system, true);
  Integrators::updateCenterOfMassAndQuaternionGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.spanOfGroupData(), system.framework, system.spanOfFrameworkDynamics(), system.spanOfFrameworkGroupData());
}

void giveVelocities(System& system, std::size_t seed, bool thermostat)
{
  RandomNumber random(seed);
  Integrators::initializeVelocities(random, system.moleculeData, system.spanOfMoleculeAtoms(),
                                    system.spanOfMoleculeDynamics(), system.components, system.temperature);
  Integrators::removeCenterOfMassVelocityDrift(system.moleculeData, system.spanOfMoleculeAtoms(),
                                               system.spanOfMoleculeDynamics(), system.components);
  if (thermostat)
  {
    system.setThermostat(Thermostat(3, 1, 0.15));
    system.thermostat->initialize(random);
  }
}

struct ResidentTolerances
{
  double position;  ///< absolute, Angstrom, max over atoms
  double velocity;  ///< relative to the rms velocity, max over atoms (flexible) / molecules (rigid)
  double energy;    ///< relative, kinetic and potential energies of every step
  double drift;     ///< relative, conserved-energy drift of the resident run (NVE)
};

/// Runs `steps` steps with the host integrator (device forces, double integration) and with the resident
/// integrator (device forces, df64 integration on the device) from the same start and compares the trajectories,
/// the reported energies and, without thermostat, the conserved-energy drift. The resident state is downloaded
/// to the host every `downloadEvery` steps (the download must not perturb the trajectory).
void expectResidentMatchesHost(const std::function<System(std::size_t)>& makeSystem, PairDevice pairDevice,
                               bool thermostat, std::size_t steps, double timeStep, double skin,
                               const ResidentTolerances& tolerance, std::size_t downloadEvery = 10)
{
  System hostSystem = makeSystem(7);
  System deviceSystem = makeSystem(7);
  hostSystem.timeStep = timeStep;
  deviceSystem.timeStep = timeStep;
  giveVelocities(hostSystem, 21, thermostat);
  giveVelocities(deviceSystem, 21, thermostat);

  SpatialDecompositionSettings hostSettings = settingsFor(4, skin, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.resident = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(hostSystem);
  EXPECT_FALSE(host.usesResident());
  startState(hostSystem, host);

  SpatialDecompositionSettings deviceSettings = settingsFor(4, skin, 0.5);
  deviceSettings.pairDevice = pairDevice;
  deviceSettings.resident = true;
  // Expire the inner list between full rebuilds. Compare the replayed
  // force and kick with a host trajectory using the full outer list.
  if (deviceSystem.hasBondDipoles()) deviceSettings.pruneSkin = 0.1;
  SpatialDecompositionForceEngine device(deviceSettings);
  device.initialize(deviceSystem);
  ASSERT_TRUE(device.usesResident()) << device.writeStatus();
  startState(deviceSystem, device);

  const bool rigid = hostSystem.components[0].rigid;
  double rmsVelocity = 0.0;
  {
    std::size_t count = 0;
    if (rigid)
    {
      for (const Molecule& molecule : hostSystem.moleculeData)
      {
        rmsVelocity += double3::dot(molecule.velocity, molecule.velocity);
        ++count;
      }
    }
    else
    {
      for (const AtomDynamics& dynamics : hostSystem.spanOfMoleculeDynamics())
      {
        rmsVelocity += double3::dot(dynamics.velocity, dynamics.velocity);
        ++count;
      }
    }
    rmsVelocity = std::sqrt(rmsVelocity / static_cast<double>(count));
  }

  double hostReference = 0.0;
  double deviceReference = 0.0;
  double hostDrift = 0.0;
  double deviceDrift = 0.0;
  double maxPositionError = 0.0;
  double maxVelocityError = 0.0;
  for (std::size_t step = 1; step <= steps; ++step)
  {
    const RunningEnergy hostEnergy = hostVelocityVerlet(hostSystem, host);
    const RunningEnergy deviceEnergy = device.residentVelocityVerlet(deviceSystem);

    EXPECT_NEAR(deviceEnergy.potentialEnergy(), hostEnergy.potentialEnergy(),
                tolerance.energy * std::abs(hostEnergy.potentialEnergy()))
        << "step " << step;
    EXPECT_NEAR(deviceEnergy.translationalKineticEnergy, hostEnergy.translationalKineticEnergy,
                tolerance.energy * std::abs(hostEnergy.translationalKineticEnergy))
        << "step " << step;
    if (rigid)
    {
      EXPECT_NEAR(deviceEnergy.rotationalKineticEnergy, hostEnergy.rotationalKineticEnergy,
                  tolerance.energy * std::abs(hostEnergy.rotationalKineticEnergy))
          << "step " << step;
    }
    else
    {
      EXPECT_EQ(deviceEnergy.rotationalKineticEnergy, 0.0);
    }
    if (thermostat)
    {
      EXPECT_NEAR(deviceEnergy.NoseHooverEnergy, hostEnergy.NoseHooverEnergy,
                  tolerance.energy * std::max(1.0, std::abs(hostEnergy.NoseHooverEnergy)))
          << "step " << step;
    }

    if (step == 1)
    {
      hostReference = hostEnergy.conservedEnergy();
      deviceReference = deviceEnergy.conservedEnergy();
    }
    hostDrift = std::max(hostDrift, std::abs((hostEnergy.conservedEnergy() - hostReference) / hostReference));
    deviceDrift = std::max(deviceDrift, std::abs((deviceEnergy.conservedEnergy() - deviceReference) / deviceReference));

    if (step % downloadEvery == 0 || step == steps)
    {
      device.downloadResidentState(deviceSystem);
      std::span<const Atom> hostAtoms = hostSystem.spanOfMoleculeAtoms();
      std::span<const Atom> deviceAtoms = deviceSystem.spanOfMoleculeAtoms();
      for (std::size_t i = 0; i < hostAtoms.size(); ++i)
      {
        const double3 difference = deviceAtoms[i].position - hostAtoms[i].position;
        maxPositionError = std::max(maxPositionError, std::sqrt(double3::dot(difference, difference)));
      }
      if (rigid)
      {
        for (std::size_t m = 0; m < hostSystem.moleculeData.size(); ++m)
        {
          const double3 difference =
              deviceSystem.moleculeData[m].velocity - hostSystem.moleculeData[m].velocity;
          maxVelocityError = std::max(maxVelocityError, std::sqrt(double3::dot(difference, difference)));
        }
      }
      else
      {
        std::span<const AtomDynamics> hostDynamics = hostSystem.spanOfMoleculeDynamics();
        std::span<const AtomDynamics> deviceDynamics = deviceSystem.spanOfMoleculeDynamics();
        for (std::size_t i = 0; i < hostDynamics.size(); ++i)
        {
          const double3 difference = deviceDynamics[i].velocity - hostDynamics[i].velocity;
          maxVelocityError = std::max(maxVelocityError, std::sqrt(double3::dot(difference, difference)));
        }
      }
    }
  }
  EXPECT_LT(maxPositionError, tolerance.position);
  EXPECT_LT(maxVelocityError, tolerance.velocity * rmsVelocity);
  if (!thermostat)
  {
    // the resident integrator conserves the energy as well as the host integrator does (the drift of the host
    // run is that of the single-precision forces and the time step, not of the integration arithmetic)
    EXPECT_LE(deviceDrift, 1.1 * hostDrift + tolerance.drift) << "host drift " << hostDrift;
  }
  // the resident path integrates on the device: a single host force evaluation at the start, and the rebuild
  // decisions from the device displacement check agree with the host's
  EXPECT_EQ(device.timings().steps, steps + 1);
  EXPECT_GE(device.timings().rebuilds, 2uz);
  EXPECT_NEAR(static_cast<double>(device.timings().rebuilds), static_cast<double>(host.timings().rebuilds), 1.0);
}

System makeWaterSystem(std::size_t seed)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {343}, 5);
  RandomNumber random(seed);
  randomizeConfiguration(system, random);
  return system;
}
}  // namespace

TEST_P(SpatialDecompositionDevice, resident_bond_dipoles_follow_rigid_molecules)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  const auto makeSystem = [](std::size_t seed)
  {
    auto s = makeWaterSystem(seed);
    s.components[0].bondDipoles = {{0, 1, 0.075}, {0, 2, -0.035}};
    return s;
  };
  expectResidentMatchesHost(makeSystem, device, false, 50, 0.001, 0.3,
                            {.position = 1e-3, .velocity = 1e-3, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_flexible_mixture_energy_matches_direct_ewald)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  RandomNumber random(17);
  auto source = makeChainSystem(false, random, 6);
  auto chain = source.components[0];
  auto shorter = makeChainSystem(false, random, 4).components[0];
  shorter.name = "short";
  chain.bondDipoles = {{0, 1, 0.16}, {1, 2, -0.07}, {2, 3, 0.15}};
  ASSERT_FALSE(chain.rigid);
  ASSERT_EQ(chain.intraMolecularPotentials.exclusions.scaledPairs.size(), 3uz);
  ASSERT_FALSE(chain.intraMolecularPotentials.exclusions.isExcludedFromPairList(0, 5));
  for (bool mixture : {false, true})
    for (bool polarize : {false, true})
    {
      SCOPED_TRACE(mixture);
      SCOPED_TRACE(polarize);
      auto ff = source.forceField;
      for (auto& type : ff.pseudoAtoms) type.polarizability = 0.3;
      ff.computePolarization = ff.useEwaldGuestPolarization = polarize;
      ff.omitInterPolarization = false;
      std::vector<Component> components{chain};
      std::vector<std::size_t> populations{27};
      if (mixture)
      {
        components.push_back(shorter);
        populations = {17, 10};
      }
      System initial(ff, source.simulationBox, false, 300.0, 1e5, 1.0, {}, components, {}, populations, 5);
      randomizeConfiguration(initial, random);
      // In the polarized mixture one charge and a bond centre are within
      // 1e-6 A of 9 A. The middle case needs the low parts of the coordinates.
      for (double cutoff : {8.999, 9.0, 9.001})
      {
        if (cutoff >= 9.0 && !(mixture && polarize)) continue;
        SCOPED_TRACE(cutoff);
        auto s = initial;
        s.forceField.cutOffCoulomb = cutoff;
        s.timeStep = 0.0002;
        auto settings = settingsFor(2, 1.0, 0.45);
        settings.interpolationOrder = 6;
        settings.pairDevice = GetParam();
        settings.deviceMesh = settings.deviceBonded = settings.resident = true;
        SpatialDecompositionForceEngine engine(settings);
        engine.initialize(s);
        ASSERT_TRUE(engine.canSampleComponentEnergy());
        engine.computeGradients(s);
        for (int step = 0; step < 5; ++step)
        {
          auto e = engine.residentVelocityVerlet(s);
          if (step != 0 && step != 4) continue;
          SCOPED_TRACE(step);
          e += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
          auto sample = engine.sampleComponentEnergy(s, e);
          auto repeat = sample;
          const auto* matrix = repeat.interComponentEnergies.data();
          repeat.componentEnergy(0, 0).CoulombicReal.energy += 123.0;
          repeat.frameworkEnergy.energy = 123.0;
          engine.sampleComponentEnergy(s, e, repeat);
          EXPECT_EQ(matrix, repeat.interComponentEnergies.data());
          EXPECT_NEAR(sample.totalEnergy.energy, repeat.totalEnergy.energy, 1.e-8);
          engine.downloadResidentState(s);
          auto exact = s.computeMolecularPressure().first;
          checkComponentEnergies(sample, exact, components.size(), false);
          EXPECT_NEAR(sample.totalEnergy.energy, e.potentialEnergy(), 3.e-4 * std::max(1.0, std::abs(e.potentialEnergy())));
        }
      }
    }
}

TEST_P(SpatialDecompositionDevice, resident_batched_sample_reduces_uneven_flexible_components)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  RandomNumber random(157);
  auto source = makeChainSystem(false, random, 6);
  auto chain = source.components.front();
  chain.bondDipoles = {{0, 1, 0.16}, {1, 2, -0.07}, {2, 3, 0.15}};
  auto shortChain = makeChainSystem(false, random, 4).components.front();
  shortChain.name = "short";
  auto empty = chain;
  empty.name = "empty";
  // The first row has 33 atom groups and 97 dipole groups, spanning
  // two reduction chunks. Both occupied species end in short bonded groups.
  System s(source.forceField, source.simulationBox, false, 300.0, 1e5, 1.0, {},
           {chain, empty, shortChain}, {}, {43, 0, 3}, 5);
  randomizeConfiguration(s, random);
  s.timeStep = 0.0001;
  auto settings = settingsFor(2, 1.0, 0.45);
  settings.interpolationOrder = 6;
  settings.pairDevice = GetParam();
  settings.deviceMesh = settings.deviceBonded = settings.resident = true;
  SpatialDecompositionForceEngine engine(settings);
  engine.computeGradients(s);
  ASSERT_TRUE(engine.canSampleComponentEnergy());
  const auto status = engine.writeStatus();
  EXPECT_TRUE(status.contains("bonded groups in 1 launch"));
  EXPECT_TRUE(status.contains("5 device reduction groups"));
  for (int step = 0; step < 2; ++step)
  {
    auto energy = engine.residentVelocityVerlet(s);
    EXPECT_TRUE(engine.writeTimings().contains("bytes in one read"));
    energy += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
    auto sampled = engine.sampleComponentEnergy(s, energy);
    engine.sampleComponentEnergy(s, energy, sampled);
    engine.downloadResidentState(s);
    auto exact = s.computeMolecularPressure().first;
    checkComponentEnergies(sampled, exact, 3, false);
  }
}

TEST_P(SpatialDecompositionDevice, resident_bond_dipoles_follow_flexible_chains)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  const auto makeSystem = [](std::size_t seed)
  {
    RandomNumber random(seed);
    auto s = makeChainSystem(false, random);
    s.components[0].bondDipoles = {{0, 1, 0.16}, {1, 2, -0.07}, {2, 3, 0.15}};
    return s;
  };
  expectResidentMatchesHost(makeSystem, device, true, 50, 0.001, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_ewald_guest_polarization)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  for (bool moments : {false, true})
  {
    SCOPED_TRACE(moments);
    const auto makeSystem = [moments](std::size_t seed)
    {
      auto s = makeWaterSystem(seed);
      if (moments) s.components[0].bondDipoles = {{0, 1, 0.075}, {0, 2, -0.035}};
      s.forceField.computePolarization = true;
      s.forceField.omitInterPolarization = false;
      s.forceField.useEwaldGuestPolarization = true;
      for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.6;
      return s;
    };
    expectResidentMatchesHost(makeSystem, device, false, 50, 0.001, 0.3,
                              {.position = 1e-3, .velocity = 1e-3, .energy = 1e-4, .drift = 1e-5});
  }
}

TEST_P(SpatialDecompositionDevice, resident_mutual_polarization)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  using P = ForceFieldSettings::Polarization;
  for (auto [moments, full] : {std::pair{false, false}, {true, false}, {true, true}, {false, true}})
  {
    SCOPED_TRACE(moments);
    SCOPED_TRACE(full);
    auto system = makeWaterSystem(17);
    auto& ff = system.forceField;
    if (moments) system.components[0].bondDipoles = {{0, 1, 0.075}, {0, 2, -0.035}};
    ff.computePolarization = ff.useEwaldGuestPolarization = true;
    ff.omitInterPolarization = false;
    ff.settings.polarization.model = P::Model::Mutual;
    ff.settings.polarization.damping = full ? P::Damping::TholeFull : moments ? P::Damping::Thole : P::Damping::None;
    // Deliberately screen over several angstroms to distinguish the damped
    // operator from an unscreened tensor at typical intermolecular distances.
    ff.settings.polarization.thole = 0.025;
    if (moments) ff.settings.polarization.tolerance = 1.e-6;
    for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
    if (moments)
      for (auto& atom : system.spanOfMoleculeAtoms()) atom.charge = 0.0;
    system.timeStep = 0.0001;
    giveVelocities(system, 97, true);
    auto settings = settingsFor(2, 0.25);
    settings.pairDevice = device;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    ASSERT_TRUE(engine.usesResident()) << engine.writeStatus();
    startState(system, engine);
    RunningEnergy energy;
    for (int step = 0; step < 5; ++step) energy = engine.residentVelocityVerlet(system);
    engine.downloadResidentState(system);
    const auto gradients = gradientsOf(system);
    const auto pressure = engine.molecularPressureTensor();
    const auto exact = system.computeTotalEnergies();
    EXPECT_LT(exact.polarization, 0.0);
    EXPECT_NEAR(energy.polarization, exact.polarization, 0.002 * std::abs(exact.polarization));
    const auto reference = system.computeMolecularPressure();
    EXPECT_LT(maxAbsDifference(pressure, reference.second), 0.002 * maxAbs(reference.second));
    EXPECT_LT(rmsDifference(gradients, gradientsOf(system)), 0.002 * rmsNorm(gradients));
    EXPECT_NE(engine.writeStatus().find("resident mutual polarization PCG"), std::string::npos);
    EXPECT_EQ(engine.writeStatus().find("single-precision recursive residual") != std::string::npos, !moments);
    const auto [iterations, residual] = engine.lastMutualSolve();
    EXPECT_GT(iterations, 1uz);
    EXPECT_LE(residual, ff.settings.polarization.tolerance);
    EnergyStatus sampled;
    engine.sampleBulkEnergy(system, energy, sampled);
    EXPECT_DOUBLE_EQ(sampled.polarizationEnergy.energy, energy.polarization);
    EXPECT_EQ(sampled.componentEnergy(0, 0).directPolarizationTotal, 0.0);

    ff.settings.polarization.maximumIterations = 1;
    SpatialDecompositionForceEngine limited(settings);
    limited.initialize(system);
    EXPECT_THROW(startState(system, limited), std::runtime_error);
  }
}

TEST_P(SpatialDecompositionDevice, mutual_pcg_distinguishes_overflow_from_periodic_contact)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto settings = settingsFor(2);
  settings.pairDevice = GetParam();
  for (const bool contact : {false, true})
  {
    SCOPED_TRACE(contact);
    auto system = makeWaterSystem(17);
    auto& ff = system.forceField;
    ff.computePolarization = ff.useEwaldGuestPolarization = true;
    ff.omitInterPolarization = false;
    ff.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
    ff.settings.polarization.thole = 0.39;
    // The large alpha fits in float after unit conversion, but alpha*E overflows.
    for (auto& type : ff.pseudoAtoms) type.polarizability = contact ? 0.6 : 1.e43;
    if (contact) system.spanOfMoleculeAtoms().back().position.x += system.simulationBox.lengthA;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    try
    {
      engine.computeGradients(system, true);
      FAIL() << "Expected the initial PCG reduction to reject the configuration";
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string_view(error.what()).find(contact ? "own periodic image" : "invalid curvature"),
                std::string_view::npos) << error.what();
    }
  }
}

TEST_P(SpatialDecompositionDevice, mutual_mesh_detects_overlapping_stencil_overflow)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  DeviceStep step;
  step.initialize(GetParam());
  auto& context = step.deviceContext();
  DeviceMesh mesh;
  mesh.initialize(context, 4);
  mesh.setup({24, 24, 24}, 0.32, 1.0);
  mesh.setSlots(1);
  mesh.setDeviceDipoles(0, true, false, 0, true);
  mesh.updateBox(SimulationBox(24, 24, 24));

  constexpr std::uint32_t count = 2048;
  std::array<float, 8 * count> data{};
  DeviceBufferOwner position, force, sites, gradients;
  for (auto* buffer : {&position, &force, &sites, &gradients})
    buffer->allocate(context, sizeof(data), DeviceMemory::Device);
  context.write(position.get(), 0, sizeof(data), data.data(), true);
  context.write(force.get(), 0, sizeof(data), data.data(), true);
  mesh.enqueue(position.get(), force.get(), false);
  // All sources have the same support. Each direction is individually
  // bounded, but their sum exceeds the fixed-point range at several points.
  for (const float moment : {1.0f, -1.0f, 0.01f})
  {
    for (std::size_t i = 0; i < count; ++i)
    {
      data[8*i] = data[8*i+1] = data[8*i+2] = 4.0f;
      data[8*i+3] = 1.0f;
      data[8*i+4] = moment;
      data[8*i+5] = data[8*i+6] = data[8*i+7] = 0.0f;
    }
    context.write(sites.get(), 0, sizeof(data), data.data(), true);
    mesh.enqueueMutualField(sites.get(), gradients.get(), count);
    context.read(gradients.get(), 0, sizeof(data), data.data());
    context.finish();
    bool flagged = false;
    for (std::size_t i = 0; i < count; ++i) flagged |= data[8*i+7] != 0.0f;
    EXPECT_EQ(flagged, std::abs(moment) == 1.0f);
  }
}

TEST_P(SpatialDecompositionDevice, zero_field_mutual_polarization)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  auto system = makeWaterSystem(17);
  auto& ff = system.forceField;
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  ff.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
  ff.settings.polarization.thole = 0.39;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.6;
  for (auto& atom : system.spanOfMoleculeAtoms()) atom.charge = 0.0;
  auto settings = settingsFor(2);
  settings.pairDevice = device;
  settings.resident = false;
  EXPECT_THROW(SpatialDecompositionForceEngine(settings).validateLayout(system), std::runtime_error);
  settings.resident = true;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  EXPECT_EQ(engine.computeGradients(system, true).polarization, 0.0);
  EXPECT_EQ(engine.lastMutualSolve().first, 0uz);
  EXPECT_EQ(engine.lastMutualSolve().second, 0.0);

  // The permanent field is weak enough that (alpha*r)^2 underflows
  // during the solve while the preconditioned norm remains nonzero.
  auto weak = makeWaterSystem(17);
  weak.forceField = ff;
  weak.forceField.settings.polarization.tolerance = 1.e-3;
  for (auto& atom : weak.spanOfMoleculeAtoms()) atom.charge *= 1.e-16;
  SpatialDecompositionForceEngine small(settings);
  small.initialize(weak);
  EXPECT_LT(small.computeGradients(weak, true).polarization, 0.0);
  EXPECT_GT(small.lastMutualSolve().first, 0uz);
  EXPECT_LE(small.lastMutualSolve().second, weak.forceField.settings.polarization.tolerance);
}

TEST_P(SpatialDecompositionDevice, resident_bond_dipole_pressure_follows_the_cell)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  for (bool tensor : {false, true})
  {
    SCOPED_TRACE(tensor);
    auto system = makeWaterSystem(17);
    system.components[0].bondDipoles = {{0, 1, 0.12}, {0, 2, -0.08}};
    system.timeStep = 0.001;
    giveVelocities(system, 97, true);
    system.thermobarostat =
        Thermobarostat(tensor ? MolecularDynamicsEnsemble::NPTPR : MolecularDynamicsEnsemble::NPT,
                       tensor ? CellMinimizationType::Regular : CellMinimizationType::Isotropic, MonoclinicAngleType::Beta, 300.0,
                       system.pressure, system.timeStep, system.translationalDegreesOfFreedom, 3, 1, 1.0);
    RandomNumber random(51);
    system.thermobarostat->initialize(random);
    if (tensor) system.thermobarostat->cellVelocity.ay = system.thermobarostat->cellVelocity.bx = 0.1;
    const auto initialCell = system.simulationBox.cell;
    const double initialVolume = system.simulationBox.volume;
    auto settings = settingsFor(2, 0.25);
    // Start the host mesh at the same cell so both solvers keep the same FFT dimensions.
    SpatialDecompositionForceEngine reference(settings);
    reference.initialize(system);
    settings.pairDevice = device;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    ASSERT_TRUE(engine.usesResident()) << engine.writeStatus();
    startState(system, engine);
    RunningEnergy energy;
    for (std::size_t step = 0; step < 25; ++step) energy = engine.residentVelocityVerlet(system);
    EXPECT_NE(system.simulationBox.volume, initialVolume);
    if (tensor) EXPECT_NE(system.simulationBox.cell.bx, initialCell.bx);
    engine.downloadResidentState(system);
    const auto gradients = gradientsOf(system);
    const auto fresh = reference.computeGradients(system, true);
    EXPECT_NEAR(energy.potentialEnergy(), fresh.potentialEnergy(), 1.e-4 * std::abs(fresh.potentialEnergy()));
    EXPECT_LT(rmsDifference(gradients, gradientsOf(system)), 1.e-4 * rmsNorm(gradients));
    const auto pressure = reference.molecularPressureTensor();
    EXPECT_LT(maxAbsDifference(pressure, engine.molecularPressureTensor()), 1.e-4 * maxAbs(pressure));
  }
}

TEST_P(SpatialDecompositionDevice, engine_rejects_collapsed_bond_dipole)
{
  const auto device = GetParam();
  if (!DeviceStep::available(device)) GTEST_SKIP() << "no " << pairDeviceName(device) << " device";
  auto system = makeWaterSystem(18);
  system.components[0].bondDipoles = {{0, 1, 0.12}};
  auto atoms = system.spanOfMoleculeAtoms();
  atoms[1].position = atoms[0].position;
  auto settings = settingsFor(2);
  settings.pairDevice = device;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  EXPECT_THROW(engine.computeGradients(system), std::runtime_error);
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_rigid_water_nve)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // 100 steps of 1 fs with a 0.5 A skin: several neighbour-list rebuilds from the device displacement check (the
  // trajectories of the two integrators separate exponentially from the rounding of the single-precision
  // positions; the per-step energies agree to the force precision)
  expectResidentMatchesHost(makeWaterSystem, pairDevice, false, 100, 0.001, 0.5,
                            {.position = 1e-3, .velocity = 1e-3, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_rigid_water_nvt)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  expectResidentMatchesHost(makeWaterSystem, pairDevice, true, 60, 0.002, 0.3,
                            {.position = 1e-3, .velocity = 1e-3, .energy = 1e-4, .drift = 1e-5});
}

// The MD driver samples the temperatures every cycle but refreshes the host copy of the resident state only when
// it needs it (every 'PrintEvery' cycles): the samples have to come from the kinetic energies the step reduced on
// the device (System::sampleProperties with kineticEnergiesFromRunningEnergies), not from the host velocities,
// which stay what they were at the last download.
TEST_P(SpatialDecompositionDevice, resident_integrator_temperature_samples_follow_the_device_kinetic_energies)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makeWaterSystem(7);
  system.timeStep = 0.002;
  giveVelocities(system, 21, true);

  SpatialDecompositionSettings settings = settingsFor(4, 0.3, 0.5);
  settings.pairDevice = pairDevice;
  settings.resident = true;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  ASSERT_TRUE(engine.usesResident()) << engine.writeStatus();
  startState(system, engine);

  const double translationalDegrees =
      static_cast<double>(system.translationalDegreesOfFreedom - system.translationalCenterOfMassConstraint);
  const double rotationalDegrees = static_cast<double>(system.rotationalDegreesOfFreedom);
  auto hostTranslationalTemperature = [&]
  {
    return 2.0 *
           Integrators::computeTranslationalKineticEnergy(
               system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
               system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
               system.spanOfGroupData(), system.spanOfFrameworkGroupData()) /
           (Units::KB * translationalDegrees);
  };
  const double initialTemperature = hostTranslationalTemperature();

  // 20 steps without a download, sampled every step as the driver does (block 0)
  const std::size_t steps = 20;
  double expectedTranslational = 0.0;
  double expectedRotational = 0.0;
  double expectedOverall = 0.0;
  for (std::size_t step = 1; step <= steps; ++step)
  {
    system.runningEnergies = engine.residentVelocityVerlet(system);
    system.sampleProperties(0, 0, step, true);
    const double translational = system.runningEnergies.translationalKineticEnergy;
    const double rotational = system.runningEnergies.rotationalKineticEnergy;
    expectedTranslational += 2.0 * translational / (Units::KB * translationalDegrees);
    expectedRotational += 2.0 * rotational / (Units::KB * rotationalDegrees);
    expectedOverall += 2.0 * (translational + rotational) / (Units::KB * (translationalDegrees + rotationalDegrees));
  }
  expectedTranslational /= static_cast<double>(steps);
  expectedRotational /= static_cast<double>(steps);
  expectedOverall /= static_cast<double>(steps);
  EXPECT_NEAR(system.averageTranslationalTemperature.averaged(0), expectedTranslational, 1e-10 * expectedTranslational);
  EXPECT_NEAR(system.averageRotationalTemperature.averaged(0), expectedRotational, 1e-10 * expectedRotational);
  EXPECT_NEAR(system.averageTemperature.averaged(0), expectedOverall, 1e-10 * expectedOverall);

  // the host velocities are still those of the start: a sample from them (block 1) repeats the initial
  // temperature, which the dynamics have moved away from
  EXPECT_EQ(hostTranslationalTemperature(), initialTemperature);
  system.sampleProperties(0, 1, steps + 1, false);
  EXPECT_EQ(system.averageTranslationalTemperature.averaged(1), initialTemperature);
  EXPECT_GT(std::abs(expectedTranslational - initialTemperature), 1e-6 * initialTemperature);

  // after a download the host velocities carry the state of the last step: the two ways of sampling agree
  engine.downloadResidentState(system);
  const double lastTemperature = 2.0 * system.runningEnergies.translationalKineticEnergy / (Units::KB * translationalDegrees);
  EXPECT_NEAR(hostTranslationalTemperature(), lastTemperature, 1e-5 * lastTemperature);
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_flexible_chains_nve)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  const auto makeSystem = [](std::size_t seed)
  {
    RandomNumber random(seed);
    return makeChainSystem(false, random);
  };
  expectResidentMatchesHost(makeSystem, pairDevice, false, 100, 0.001, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_flexible_chains_nvt)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  const auto makeSystem = [](std::size_t seed)
  {
    RandomNumber random(seed);
    return makeChainSystem(false, random);
  };
  expectResidentMatchesHost(makeSystem, pairDevice, true, 60, 0.001, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_integrator_resumes_after_host_evaluation)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // a host force evaluation in between (status report, restart) invalidates the device copy: the next resident
  // step re-uploads the host state and continues the same trajectory
  System uninterrupted = makeWaterSystem(3);
  System interrupted = makeWaterSystem(3);
  uninterrupted.timeStep = 0.002;
  interrupted.timeStep = 0.002;
  giveVelocities(uninterrupted, 5, true);
  giveVelocities(interrupted, 5, true);

  SpatialDecompositionSettings settings = settingsFor(4, 1.0, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine first(settings);
  first.initialize(uninterrupted);
  startState(uninterrupted, first);
  SpatialDecompositionForceEngine second(settings);
  second.initialize(interrupted);
  startState(interrupted, second);
  ASSERT_TRUE(first.usesResident());
  ASSERT_TRUE(second.usesResident());

  for (std::size_t step = 0; step < 10; ++step)
  {
    first.residentVelocityVerlet(uninterrupted);
    second.residentVelocityVerlet(interrupted);
  }
  second.downloadResidentState(interrupted);
  const RunningEnergy hostEvaluation = second.computeGradients(interrupted, true);
  Integrators::updateCenterOfMassAndQuaternionGradients(
      interrupted.moleculeData, interrupted.spanOfMoleculeAtoms(), interrupted.spanOfMoleculeDynamics(),
      interrupted.components, interrupted.spanOfGroupData(), interrupted.framework,
      interrupted.spanOfFrameworkDynamics(), interrupted.spanOfFrameworkGroupData());
  for (std::size_t step = 0; step < 10; ++step)
  {
    const RunningEnergy a = first.residentVelocityVerlet(uninterrupted);
    const RunningEnergy b = second.residentVelocityVerlet(interrupted);
    EXPECT_NEAR(a.potentialEnergy(), b.potentialEnergy(), 1e-5 * std::abs(a.potentialEnergy())) << "step " << step;
    EXPECT_NEAR(a.translationalKineticEnergy, b.translationalKineticEnergy, 1e-5 * a.translationalKineticEnergy)
        << "step " << step;
    EXPECT_NEAR(a.rotationalKineticEnergy, b.rotationalKineticEnergy, 1e-5 * a.rotationalKineticEnergy)
        << "step " << step;
  }
  // the host evaluation saw the state of step 10
  EXPECT_NE(hostEvaluation.potentialEnergy(), 0.0);
  first.downloadResidentState(uninterrupted);
  second.downloadResidentState(interrupted);
  std::span<const Atom> a = uninterrupted.spanOfMoleculeAtoms();
  std::span<const Atom> b = interrupted.spanOfMoleculeAtoms();
  double maxDifference = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i)
  {
    const double3 difference = a[i].position - b[i].position;
    maxDifference = std::max(maxDifference, std::sqrt(double3::dot(difference, difference)));
  }
  EXPECT_LT(maxDifference, 1e-5);
}

void DOUBLE3_EXPECT_NEAR(double3 a, double3 b, double tol);

namespace
{
std::vector<double3> positionsOf(const System& system)
{
  std::vector<double3> result;
  for (const Atom& atom : system.spanOfMoleculeAtoms()) result.push_back(atom.position);
  return result;
}

// A dilute lattice of waters (no overlaps, so that the short trajectories stay well-behaved) with the running
// energies of the system set as the Monte Carlo drivers do before the moves.
System makeHybridMCWaterSystem(ForceField& forceField, Component& water, RandomNumber& random)
{
  System system =
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {water}, {}, {216}, 5);
  randomizeConfiguration(system, random);
  system.runningEnergies = system.computeTotalEnergies();
  system.numberOfHybridMCSteps = 5;
  system.forceEngineSettings = settingsFor(2);
  return system;
}
}  // namespace

TEST(spatial_decomposition, hybrid_mc_engine_path_follows_the_exact_trajectory_rigid_water)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  RandomNumber configuration(11);
  System exact = makeHybridMCWaterSystem(forceField, water, configuration);
  System engine = exact;
  exact.hybridMCUseForceEngine = false;
  engine.hybridMCUseForceEngine = true;
  exact.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 5e-4);
  engine.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 5e-4);

  // the same random stream: the same Boltzmann velocities and the same acceptance draw
  RandomNumber randomExact(5);
  RandomNumber randomEngine(5);
  const std::optional<RunningEnergy> acceptedExact = MC_Moves::hybridMCMove(randomExact, exact);
  const std::optional<RunningEnergy> acceptedEngine = MC_Moves::hybridMCMove(randomEngine, engine);
  ASSERT_TRUE(acceptedExact.has_value());
  ASSERT_TRUE(acceptedEngine.has_value());
  ASSERT_TRUE(engine.hybridMCForceEngine != nullptr);
  EXPECT_TRUE(exact.hybridMCForceEngine == nullptr);

  // The engine forces (mesh Ewald, tabulated erfc) steer the same trajectory to within their accuracy, in the frame
  // of the centre of mass. The exact path removes the drift of the velocities it draws, as its forces conserve the
  // momentum; the mesh forces of the engine do not, and its trajectory keeps the drift of the draw (off the P = 0
  // hyperplane the reverse move could not draw its end point). The two therefore differ by the displacement of
  // the centre of mass over the trajectory, the same for every atom.
  const std::vector<double3> exactPositions = positionsOf(exact);
  std::vector<double3> enginePositions = positionsOf(engine);
  ASSERT_EQ(enginePositions.size(), exactPositions.size());
  double3 drift{};
  for (std::size_t i = 0; i != enginePositions.size(); ++i) drift += enginePositions[i] - exactPositions[i];
  drift = drift / static_cast<double>(enginePositions.size());
  EXPECT_GT(drift.length(), 1e-5);
  for (double3& position : enginePositions) position -= drift;
  EXPECT_LT(rmsDifference(enginePositions, exactPositions), 1e-5);

  // the returned energies are the exact energies of the new configuration (what the caller stores as the running
  // energies), tail correction included, kinetic energies of the trajectory attached
  const RunningEnergy recomputed = engine.computeTotalEnergies();
  EXPECT_NEAR(acceptedEngine->potentialEnergy(), recomputed.potentialEnergy(),
              1e-10 * std::abs(recomputed.potentialEnergy()));
  EXPECT_NEAR(acceptedEngine->moleculeMoleculeVDW, recomputed.moleculeMoleculeVDW,
              1e-10 * std::abs(recomputed.moleculeMoleculeVDW));
  EXPECT_NEAR(acceptedEngine->ewald_fourier, recomputed.ewald_fourier, 1e-10 * std::abs(recomputed.ewald_fourier));
  EXPECT_NEAR(acceptedEngine->tail, recomputed.tail, 1e-10 * std::abs(recomputed.tail));
  EXPECT_GT(acceptedEngine->translationalKineticEnergy, 0.0);
  EXPECT_GT(acceptedEngine->rotationalKineticEnergy, 0.0);
  EXPECT_NEAR(acceptedEngine->potentialEnergy(), acceptedExact->potentialEnergy(),
              1e-6 * std::abs(acceptedExact->potentialEnergy()));
  EXPECT_DOUBLE_EQ(engine.timeStep, 5e-4);

  // the stored Ewald structure factors belong to the new configuration: a subsequent move must see no difference
  const EwaldStructureFactor stored = engine.storedEik;
  engine.computeTotalEnergies();
  ASSERT_EQ(stored.size(), engine.storedEik.size());
  for (std::size_t k = 0; k < stored.size(); ++k)
  {
    EXPECT_NEAR(std::abs(stored.sum[k] - engine.storedEik.sum[k]), 0.0, 1e-9);
  }
}

TEST(spatial_decomposition, hybrid_mc_engine_path_restores_the_state_on_rejection)
{
  ForceField forceField = makeWaterForceField();
  Component water = makeWater(forceField);
  RandomNumber configuration(13);
  System system = makeHybridMCWaterSystem(forceField, water, configuration);
  // a time step far too large: the energy drift makes the rejection (almost) certain
  system.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 0.05);

  const std::vector<double3> initialPositions = positionsOf(system);
  const std::vector<Molecule> initialMolecules = system.moleculeData;
  const EwaldStructureFactor initialStored(system.storedEik);
  const RunningEnergy initialEnergies = system.runningEnergies;

  RandomNumber random(17);
  std::optional<RunningEnergy> accepted;
  std::size_t rejected = 0;
  for (std::size_t attempt = 0; attempt < 5 && !accepted.has_value(); ++attempt)
  {
    accepted = MC_Moves::hybridMCMove(random, system);
    if (accepted.has_value()) break;
    ++rejected;
    const std::vector<double3> positions = positionsOf(system);
    for (std::size_t i = 0; i < positions.size(); ++i)
    {
      DOUBLE3_EXPECT_NEAR(positions[i], initialPositions[i], 0.0);
    }
    for (std::size_t m = 0; m < initialMolecules.size(); ++m)
    {
      DOUBLE3_EXPECT_NEAR(system.moleculeData[m].centerOfMassPosition, initialMolecules[m].centerOfMassPosition, 0.0);
      EXPECT_EQ(system.moleculeData[m].orientation.r, initialMolecules[m].orientation.r);
    }
    ASSERT_EQ(system.storedEik.size(), initialStored.size());
    for (std::size_t k = 0; k < initialStored.size(); ++k)
    {
      EXPECT_EQ(system.storedEik.sum[k], initialStored.sum[k]);
    }
    EXPECT_FALSE(system.thermostat.has_value());
    EXPECT_DOUBLE_EQ(system.timeStep, 0.0005);
    // the restored configuration has the running energies it had
    const RunningEnergy recomputed = system.computeTotalEnergies();
    EXPECT_NEAR(recomputed.potentialEnergy(), initialEnergies.potentialEnergy(),
                1e-10 * std::abs(initialEnergies.potentialEnergy()));
  }
  EXPECT_GT(rejected, 0uz);
}

TEST(spatial_decomposition, hybrid_mc_engine_path_flexible_chains_matches_the_exact_energy)
{
  ForceField forceField = ForceField(
      {{"CH2", false, 14.02658, 0.0, 0.0, 8, false}, {"O", false, 15.9994, 0.0, 0.0, 8, false}},
      {{56.0, 3.96}, {80.0, 3.1}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(14, 14, 14);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 196;

  ConnectivityTable connectivityTable(3);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;
  Potentials::IntraMolecularPotentials intraMolecularPotentials{};
  intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {96500.0, 1.54}),
                                    BondPotential({1, 2}, BondType::Harmonic, {96500.0, 1.43})};
  intraMolecularPotentials.bends = {BendPotential({0, 1, 2}, BendType::Harmonic, {62500.0, 114.0})};
  Component chain = Component(
      forceField, "chain", 500.0, 4871800.0, 0.0993,
      {Atom({0.0, 0.0, 0.0}, 0.3, 1.0, 0, 0, 0, false, false), Atom({1.54, 0.0, 0.0}, 0.2, 1.0, 0, 0, 0, false, false),
       Atom({2.1, 1.3, 0.0}, -0.5, 1.0, 0, 1, 0, false, false)},
      connectivityTable, intraMolecularPotentials, 5, 21);

  System system =
      System(forceField, SimulationBox(32.0, 32.0, 32.0), false, 300.0, 1e5, 1.0, {}, {chain}, {}, {125}, 5);
  RandomNumber configuration(3);
  randomizeConfiguration(system, configuration);
  system.runningEnergies = system.computeTotalEnergies();
  system.numberOfHybridMCSteps = 4;
  system.forceEngineSettings = settingsFor(4, 1.5, 0.5);
  system.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 2e-4);

  RandomNumber random(29);
  std::optional<RunningEnergy> accepted;
  for (std::size_t attempt = 0; attempt < 10 && !accepted.has_value(); ++attempt)
  {
    accepted = MC_Moves::hybridMCMove(random, system);
  }
  ASSERT_TRUE(accepted.has_value());
  ASSERT_TRUE(system.hybridMCForceEngine != nullptr);
  const RunningEnergy recomputed = system.computeTotalEnergies();
  EXPECT_NEAR(accepted->potentialEnergy(), recomputed.potentialEnergy(),
              1e-10 * std::abs(recomputed.potentialEnergy()));
  EXPECT_NEAR(accepted->bond, recomputed.bond, 1e-10 * std::abs(recomputed.bond));
  EXPECT_NEAR(accepted->bend, recomputed.bend, 1e-10 * std::abs(recomputed.bend));
  EXPECT_NE(accepted->bond, 0.0);
}

namespace
{
/// Moves molecule 'b' (of a single-component system of five-bead molecules) rigidly so that its atom 'atomB' sits
/// at the bond distance from atom 'atomA' of molecule 'a' along the open direction of 'atomA' (away from its
/// bonded neighbours), with 'b' rotated so that the open direction of 'atomB' points back at 'atomA': a chain-like
/// junction. The spin of 'b' about the new bond is the one that keeps its other beads farthest from every other
/// atom of the system (the rest of 'a' and the other molecules), so that the configuration has no overlaps and can
/// be integrated.
void approachMolecules(System& system, std::size_t a, std::size_t atomA, std::size_t b, std::size_t atomB,
                       double distance = 1.6, std::optional<double3> approachDirection = std::nullopt)
{
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const ConnectivityTable& connectivity = system.components[0].connectivityTable;
  const std::size_t n = system.components[0].atoms.size();
  const auto openDirection = [&](std::size_t m, std::size_t atom)
  {
    double3 sum{};
    for (std::size_t k = 0; k < n; ++k)
    {
      if (!connectivity[atom, k]) continue;
      sum += double3::normalize(atoms[n * m + k].position - atoms[n * m + atom].position);
    }
    return double3::normalize(-sum);
  };
  const double3 direction = approachDirection.value_or(openDirection(a, atomA));
  // Rodrigues: rotate 'b' about its atom 'atomB' so that openDirection(b, atomB) becomes -direction; an atom with
  // a single neighbour (a head) is tilted so that the junction bend is 110 degrees instead of collinear (the
  // dihedrals through a collinear bend are undefined)
  const double3 u = openDirection(b, atomB);
  double3 v = -direction;
  std::size_t neighbours = 0;
  for (std::size_t k = 0; k < n; ++k) neighbours += connectivity[atomB, k] ? 1 : 0;
  if (neighbours == 1)
  {
    const double3 trial = std::abs(direction.x) < 0.9 ? double3(1.0, 0.0, 0.0) : double3(0.0, 1.0, 0.0);
    const double3 perpendicular = double3::normalize(double3::cross(direction, trial));
    const double angle = 110.0 * std::numbers::pi / 180.0;
    // the bond of atomB points at cos(angle) along -direction, sin(angle) along the perpendicular
    v = -(std::cos(angle) * (-direction) + std::sin(angle) * perpendicular);
  }
  const double3 axis = double3::cross(u, v);
  const double sine = std::sqrt(double3::dot(axis, axis));
  const double cosine = double3::dot(u, v);
  const double3 pivot = atoms[n * b + atomB].position;
  for (std::size_t k = 0; k < n; ++k)
  {
    const double3 r = atoms[n * b + k].position - pivot;
    double3 rotated = r;
    if (sine > 1e-12)
    {
      const double3 unit = axis * (1.0 / sine);
      rotated = r * cosine + double3::cross(unit, r) * sine + unit * (double3::dot(unit, r) * (1.0 - cosine));
    }
    else if (cosine < 0.0)
    {
      rotated = -r;
    }
    atoms[n * b + k].position = pivot + rotated;
  }
  const double3 shift = atoms[n * a + atomA].position + distance * direction - pivot;
  for (std::size_t k = 0; k < n; ++k) atoms[n * b + k].position += shift;
  system.moleculeData[b].centerOfMassPosition += shift;

  // the spin about the bond axis: the angle with the largest minimum distance of b's beads to the other atoms
  const double3 axisPoint = atoms[n * b + atomB].position;
  const auto spun = [&](std::size_t k, double angle)
  {
    const double3 r = atoms[n * b + k].position - axisPoint;
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    return axisPoint + r * c + double3::cross(direction, r) * s + direction * (double3::dot(direction, r) * (1.0 - c));
  };
  double bestAngle = 0.0;
  double bestDistance = -1.0;
  for (std::size_t step = 0; step < 72; ++step)
  {
    const double angle = static_cast<double>(step) * (2.0 * std::numbers::pi / 72.0);
    double minimum = std::numeric_limits<double>::max();
    for (std::size_t k = 0; k < n; ++k)
    {
      if (k == atomB) continue;
      const double3 position = spun(k, angle);
      for (std::size_t j = 0; j < atoms.size(); ++j)
      {
        // not b itself, nor the bonded partner (the 1-3 distances across the new bond are set by the geometry)
        if (j / n == b || j == n * a + atomA) continue;
        const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(position - atoms[j].position);
        minimum = std::min(minimum, double3::dot(dr, dr));
      }
    }
    if (minimum > bestDistance)
    {
      bestDistance = minimum;
      bestAngle = angle;
    }
  }
  for (std::size_t k = 0; k < n; ++k) atoms[n * b + k].position = spun(k, bestAngle);
}

/// The free-radical chain growth of a 'vinyl' group (roles head, tail, side): initiation (monomer -> radical, the
/// head and tail retyped to the backbone types), propagation (radical tail - monomer head, the monomer becomes
/// the radical, its head and tail retyped; a stereocentre on the radical's tail whose next centre is the monomer)
/// and termination by combination (tail - tail, a stereocentre on both tails).
std::vector<ReactionRule> vinylChainGrowth()
{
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
  propagation.probability = 0.5;

  ReactionRule termination{};
  termination.name = "termination";
  termination.reactants = {{.label = "A", .type = "vinyl", .state = "radical"},
                           {.label = "B", .type = "vinyl", .state = "radical"}};
  termination.products = {{.state = "dead"}, {.state = "dead"}};
  termination.capture = std::array<RoleRef, 2>{RoleRef{"A", "tail"}, RoleRef{"B", "tail"}};
  termination.formBonds = {{RoleRef{"A", "tail"}, RoleRef{"B", "tail"}}};
  termination.stereo = {
      {.centre = {"A", "tail"}, .substituents = {RoleRef{"A", "head"}, RoleRef{"B", "tail"}, RoleRef{"A", "side"}}},
      {.centre = {"B", "tail"}, .substituents = {RoleRef{"B", "head"}, RoleRef{"A", "tail"}, RoleRef{"B", "side"}}}};
  return {initiation, propagation, termination};
}

/// A branched five-bead monomer (a united-atom vinyl: head 0 = CH3, tail 1 = CH2 with the side group 4, and the
/// tail's chain 2 - 3) whose head and tail take the backbone types CH2_bb / CH_bb when the group reacts. Every
/// polymer-bond template exists (all type combinations, with parameters that depend on the number of backbone
/// types in the term, so that the retyped-term overrides are non-zero), and the component's 1-4 pairs are scaled
/// by one half with the first pair containing the head (a retyped atom of a scaled pair).
///
/// With 'chargedSide' the side bead is an uncharged pseudo-atom of its own ('S') that the reactions retype to a
/// charged one ('S_bb', +0.20; the tail then goes to 'CH_bbs', -0.55, so that the molecule stays neutral): the
/// scaled pair (side, 3) has an uncharged atom in the monomer and two charged ones after the reaction.
System makePolymerSystem(std::size_t seed, std::size_t dimers, std::size_t terminations, std::uint64_t currentStep,
                         std::size_t relaxationSteps, double chiralForceConstant, double bondDistance = 1.6,
                         bool chargedSide = false, std::size_t firstPopulation = 64)
{
  std::vector<PseudoAtom> pseudoAtoms{{"CH3", false, 15.03452, 0.25, 0.0, 6, false},
                                      {"CH2", false, 14.02658, -0.25, 0.0, 6, false},
                                      {"CH2_bb", false, 14.02658, 0.35, 0.0, 6, false},
                                      {"CH_bb", false, 13.01864, -0.35, 0.0, 6, false}};
  std::vector<VDWParameters> pairParameters{{98.0, 3.75}, {46.0, 3.95}, {60.0, 3.85}, {20.0, 4.30}};
  if (chargedSide)
  {
    pseudoAtoms.push_back({"S", false, 15.03452, 0.0, 0.0, 6, false});
    pseudoAtoms.push_back({"S_bb", false, 15.03452, 0.20, 0.0, 6, false});
    pseudoAtoms.push_back({"CH_bbs", false, 13.01864, -0.55, 0.0, 6, false});
    pairParameters.push_back({98.0, 3.75});
    pairParameters.push_back({90.0, 3.80});
    pairParameters.push_back({20.0, 4.30});
  }
  ForceField forceField = ForceField(pseudoAtoms, pairParameters, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0,
                                     9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;

  ConnectivityTable connectivityTable(5);
  for (const auto [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 3uz}, std::pair{1uz, 4uz}})
  {
    connectivityTable[a, b] = true;
    connectivityTable[b, a] = true;
  }
  Potentials::IntraMolecularPotentials potentials{};
  for (const auto [a, b] : {std::pair{0uz, 1uz}, std::pair{1uz, 2uz}, std::pair{2uz, 3uz}, std::pair{1uz, 4uz}})
  {
    potentials.bonds.push_back(BondPotential({a, b}, BondType::Harmonic, {96500.0, 1.54}));
  }
  for (const auto [a, b, c] : {std::tuple{0uz, 1uz, 2uz}, std::tuple{0uz, 1uz, 4uz}, std::tuple{2uz, 1uz, 4uz},
                               std::tuple{1uz, 2uz, 3uz}})
  {
    potentials.bends.push_back(BendPotential({a, b, c}, BendType::Harmonic, {62500.0, 112.0}));
  }
  potentials.torsions = {
      TorsionPotential({0, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32}),
      TorsionPotential({4, 1, 2, 3}, TorsionType::TraPPE, {0.0, 355.03, -68.19, 791.32})};
  potentials.vanDerWaals = {VanDerWaalsPotential({0, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5),
                            VanDerWaalsPotential({4, 3}, VDWParameters::Type::LennardJones, {98.0, 3.75}, 0.5)};
  potentials.coulombs = {CoulombPotential({0, 3}, CoulombType::Coulomb, 0.25, 0.25, 0.5),
                         CoulombPotential({4, 3}, CoulombType::Coulomb, 0.0, 0.25, 0.5)};

  const std::uint16_t sideType = chargedSide ? 4 : 0;
  const std::vector<Atom> beads{Atom({-1.26, -0.89, 0.0}, 0.25, 1.0, 0, 0, 0, false, false),
                                Atom({0.0, 0.0, 0.0}, -0.25, 1.0, 0, 1, 0, false, false),
                                Atom({1.26, -0.89, 0.0}, -0.25, 1.0, 0, 1, 0, false, false),
                                Atom({2.52, 0.0, 0.0}, 0.25, 1.0, 0, 0, 0, false, false),
                                Atom({0.0, 0.77, 1.33}, 0.0, 1.0, 0, sideType, 0, false, false)};
  Component monomer =
      Component(forceField, "vinyl", 425.0, 3796000.0, 0.199, beads, connectivityTable, potentials, 5, 21);
  monomer.intra14VanDerWaalsScaling = 0.5;
  monomer.intra14ChargeChargeScaling = 0.5;
  monomer.reactiveGroups.push_back(
      ReactiveGroup{.type = "vinyl", .atoms = {{"head", 0}, {"tail", 1}, {"side", 4}}, .initialState = "monomer"});

  std::vector<Component> components{monomer};
  std::vector<std::size_t> populations{64};
  if (firstPopulation < 64)
  {
    components.push_back(monomer);
    components.back().name = "vinyl2";
    populations = {firstPopulation, 64 - firstPopulation};
  }
  System system(forceField, SimulationBox(40.0, 39.0, 41.0), false, 300.0, 1e5, 1.0, {}, components, {}, populations, 5);
  RandomNumber random(seed);
  randomizeConfiguration(system, random);

  // the templates: every combination of the types (canonical orientation only), backbone-dependent parameters
  std::vector<std::string> names{"CH3", "CH2", "CH2_bb", "CH_bb"};
  if (chargedSide) names.insert(names.end(), {"S", "S_bb", "CH_bbs"});
  const std::size_t numberOfTypes = names.size();
  const auto backbone = [](const std::string& name) { return name.contains("_bb") ? 1.0 : 0.0; };
  PolymerLinkTable& table = system.polymerLinks;
  for (std::size_t a = 0; a < numberOfTypes; ++a)
  {
    for (std::size_t b = a; b < numberOfTypes; ++b)
    {
      const double n = backbone(names[a]) + backbone(names[b]);
      table.templates.bonds.push_back(
          {.types = {names[a], names[b]}, .type = BondType::Harmonic, .parameters = {96500.0 + 5000.0 * n, 1.54 - 0.01 * n}});
    }
  }
  for (std::size_t a = 0; a < numberOfTypes; ++a)
  {
    for (std::size_t b = 0; b < numberOfTypes; ++b)
    {
      for (std::size_t c = a; c < numberOfTypes; ++c)
      {
        const double n = backbone(names[a]) + backbone(names[b]) + backbone(names[c]);
        table.templates.bends.push_back({.types = {names[a], names[b], names[c]},
                                         .type = BendType::Harmonic,
                                         .parameters = {62500.0 + 2000.0 * n, 112.0 - 1.5 * n}});
      }
    }
  }
  for (std::size_t a = 0; a < numberOfTypes; ++a)
  {
    for (std::size_t b = 0; b < numberOfTypes; ++b)
    {
      for (std::size_t c = 0; c < numberOfTypes; ++c)
      {
        for (std::size_t d = 0; d < numberOfTypes; ++d)
        {
          const std::array<std::size_t, 4> key{a, b, c, d};
          const std::array<std::size_t, 4> reversedKey{d, c, b, a};
          if (reversedKey < key) continue;
          const double n = backbone(names[a]) + backbone(names[b]) + backbone(names[c]) + backbone(names[d]);
          table.templates.torsions.push_back({.types = {names[a], names[b], names[c], names[d]},
                                              .type = TorsionType::TraPPE,
                                              .parameters = {0.0, 355.03 + 10.0 * n, -68.19, 791.32 + 20.0 * n}});
        }
      }
    }
  }
  table.templates.resolve(forceField);
  table.scheme.rules = vinylChainGrowth();
  if (chargedSide)
  {
    // the reacting group's side bead becomes charged, its tail takes the compensating charge
    for (ReactionRule& rule : table.scheme.rules)
    {
      for (ReactionRule::Product& product : rule.products)
      {
        if (product.retype.empty()) continue;
        for (auto& [role, typeName] : product.retype)
        {
          if (role == "tail") typeName = "CH_bbs";
        }
        product.retype.emplace_back("side", "S_bb");
      }
    }
  }
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = relaxationSteps;
  table.currentStep = currentStep;
  table.chiralForceConstant = chiralForceConstant * Units::KelvinToEnergy;
  table.chiralReferenceVolume = 0.6;

  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  // one group per molecule: the group index is the molecule index
  const auto apply = [&](std::size_t rule, std::initializer_list<std::size_t> groups,
                         std::initializer_list<std::int8_t> chiralities, std::uint64_t step)
  {
    const std::vector<std::int8_t> next(chiralities.size(), 0);
    table.apply(rule, std::span<const std::size_t>(groups.begin(), groups.size()),
                std::span<const std::int8_t>(chiralities.begin(), chiralities.size()), next, forceField,
                system.components, atoms, std::span<Molecule>(system.moleculeData), system.simulationBox, step);
  };

  // the first 2 * dimers molecules pair up by propagation (tail of the radical to the head of the monomer), the
  // next 2 * terminations by two initiations and a termination (tail to tail); the first half of the bonds formed
  // at step 0, the second half at step 'currentStep' / 2 (different ramp factors when a ramp is active)
  std::size_t molecule = 0;
  std::size_t formed = 0;
  const std::size_t total = dimers + terminations;
  const auto stepOf = [&](std::size_t index) { return index < total / 2 ? 0 : currentStep / 2; };
  for (std::size_t n = 0; n < dimers; ++n, molecule += 2)
  {
    const std::size_t a = molecule;
    const std::size_t b = molecule + 1;
    approachMolecules(system, a, 1, b, 0, bondDistance);
    apply(0, {a}, {}, stepOf(formed));
    const std::int8_t chirality = (n % 3 == 0) ? 0 : ((n % 3 == 1) ? 1 : -1);
    apply(1, {a, b}, {chirality}, stepOf(formed));
    ++formed;
  }
  for (std::size_t n = 0; n < terminations; ++n, molecule += 2)
  {
    const std::size_t a = molecule;
    const std::size_t b = molecule + 1;
    approachMolecules(system, a, 1, b, 1, bondDistance);
    apply(0, {a}, {}, stepOf(formed));
    apply(0, {b}, {}, stepOf(formed));
    apply(2, {a, b}, {static_cast<std::int8_t>((n % 2 == 0) ? 1 : -1), static_cast<std::int8_t>((n % 2 == 0) ? -1 : 1)},
          stepOf(formed));
    ++formed;
  }
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  return system;
}

// ---- ring opening (bond breaking) --------------------------------------------------------------------------------

/// The pseudo-atoms of the epoxy-amine model: a monomer carrying a three-membered ring (C_ep 0, CH2_ep 1, O_ep 2)
/// with a linker (CH2 3) to a primary amine (N 4); the ring opening retypes the attacked carbon and the oxygen
/// (C_op, O_op) and the amine (NH). The product types carry the index >= 5.
const std::array<std::string, 8> ringTypeNames{"C_ep", "CH2_ep", "O_ep", "CH2", "N", "C_op", "O_op", "NH"};

ForceField ringForceField()
{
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
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;
  return forceField;
}

/// The bonded parameters of the product templates: a formula in the number of product types in the term (so that
/// every retyped term changes its parameters).
double ringProductCount(std::span<const std::size_t> types)
{
  double n = 0.0;
  for (std::size_t t : types) n += t >= 5 ? 1.0 : 0.0;
  return n;
}
std::vector<double> ringTemplateBond(std::span<const std::size_t> types)
{
  const double n = ringProductCount(types);
  return {96500.0 + 5000.0 * n, 1.47 - 0.01 * n};
}
std::vector<double> ringTemplateBend(std::span<const std::size_t> types)
{
  const double n = ringProductCount(types);
  return {62500.0 + 2000.0 * n, 112.0 - 1.5 * n};
}
std::vector<double> ringTemplateTorsion(std::span<const std::size_t> types)
{
  const double n = ringProductCount(types);
  return {0.0, 355.03 + 10.0 * n, -68.19, 791.32 + 20.0 * n};
}

/// The monomer: ring bonds 0-1, 1-2, 2-0, the linker 0-3 and the amine 3-4; harmonic bonds and bends, TraPPE
/// torsions, the 1-4 pairs (1,4) and (2,4) scaled by one half.
const std::vector<std::pair<std::size_t, std::size_t>> ringMonomerBonds{{0, 1}, {1, 2}, {2, 0}, {0, 3}, {3, 4}};
const std::vector<std::array<std::size_t, 3>> ringMonomerBends{{0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {3, 0, 1}, {3, 0, 2}, {0, 3, 4}};
const std::vector<std::array<std::size_t, 4>> ringMonomerTorsions{{4, 3, 0, 1}, {4, 3, 0, 2}, {3, 0, 1, 2}, {3, 0, 2, 1}};
std::vector<double> ringMonomerBondParameters(std::size_t a, std::size_t b)
{
  const std::array<std::size_t, 2> key{std::min(a, b), std::max(a, b)};
  if (key == std::array<std::size_t, 2>{0, 3}) return {96500.0, 1.52};
  if (key == std::array<std::size_t, 2>{3, 4}) return {96500.0, 1.47};
  return {96500.0, 1.47};
}
std::vector<double> ringMonomerBendParameters(const std::array<std::size_t, 3>& bend)
{
  const bool ring = bend[0] <= 2 && bend[1] <= 2 && bend[2] <= 2;
  return {62500.0, ring ? 60.0 : (bend[1] == 3 ? 112.0 : 118.0)};
}
std::vector<double> ringMonomerTorsionParameters() { return {0.0, 355.03, -68.19, 791.32}; }

Component ringMonomer(const ForceField& forceField)
{
  ConnectivityTable connectivityTable(5);
  Potentials::IntraMolecularPotentials potentials{};
  for (const auto [a, b] : ringMonomerBonds)
  {
    connectivityTable[a, b] = true;
    connectivityTable[b, a] = true;
    potentials.bonds.push_back(BondPotential({a, b}, BondType::Harmonic, ringMonomerBondParameters(a, b)));
  }
  for (const std::array<std::size_t, 3>& bend : ringMonomerBends)
  {
    potentials.bends.push_back(BendPotential(bend, BendType::Harmonic, ringMonomerBendParameters(bend)));
  }
  for (const std::array<std::size_t, 4>& torsion : ringMonomerTorsions)
  {
    potentials.torsions.push_back(TorsionPotential(torsion, TorsionType::TraPPE, ringMonomerTorsionParameters()));
  }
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
  monomer.intra14VanDerWaalsScaling = 0.5;
  monomer.intra14ChargeChargeScaling = 0.5;
  monomer.reactiveGroups.push_back(
      ReactiveGroup{.type = "epoxide", .atoms = {{"C1", 0}, {"C2", 1}, {"O", 2}}, .initialState = "closed"});
  monomer.reactiveGroups.push_back(ReactiveGroup{.type = "amine", .atoms = {{"N", 4}}, .initialState = "primary"});
  return monomer;
}

/// The ring opening: the amine attacks the ring carbon; the C1-N bond forms, the C1-O bond breaks, C1, O and N
/// are retyped.
std::vector<ReactionRule> ringOpening()
{
  ReactionRule opening{};
  opening.name = "opening";
  opening.reactants = {{.label = "E", .type = "epoxide", .state = "closed"},
                       {.label = "A", .type = "amine", .state = "primary"}};
  opening.products = {{.state = "opened", .retype = {{"C1", "C_op"}, {"O", "O_op"}}},
                      {.state = "secondary", .retype = {{"N", "NH"}}}};
  opening.capture = std::array<RoleRef, 2>{RoleRef{"E", "C1"}, RoleRef{"A", "N"}};
  opening.formBonds = {{RoleRef{"E", "C1"}, RoleRef{"A", "N"}}};
  opening.breakBonds = {{RoleRef{"E", "C1"}, RoleRef{"E", "O"}}};
  // the second addition to the same amine (no retyping: the test of the ramp continuity compares the energy with
  // and without this reaction at its step)
  ReactionRule second{};
  second.name = "second_opening";
  second.reactants = {{.label = "E", .type = "epoxide", .state = "closed"},
                      {.label = "A", .type = "amine", .state = "secondary"}};
  second.products = {{.state = "opened"}, {.state = "tertiary"}};
  second.capture = std::array<RoleRef, 2>{RoleRef{"E", "C1"}, RoleRef{"A", "N"}};
  second.formBonds = {{RoleRef{"E", "C1"}, RoleRef{"A", "N"}}};
  second.breakBonds = {{RoleRef{"E", "C1"}, RoleRef{"E", "O"}}};
  return {opening, second};
}

/// 'molecules' epoxy-amine monomers; the first 2 * 'reactions' pair up (the amine of the second attacks the ring
/// of the first), at step 0 for the first half and at 'currentStep' / 2 for the second. With 'secondAdditions' > 0
/// the amines of the first 'secondAdditions' pairs (already secondary) also attack the rings of the molecules
/// 2 * 'reactions', 2 * 'reactions' + 1, ... at 'secondStep' ('currentStep' / 2 by default; the second rule, no
/// retyping).
System makeRingOpeningSystem(std::size_t seed, std::size_t molecules, std::size_t reactions, std::uint64_t currentStep,
                             std::size_t relaxationSteps, double bondDistance = 1.5, double boxLength = 40.0,
                             std::size_t secondAdditions = 0, std::optional<std::uint64_t> secondStep = std::nullopt)
{
  const ForceField forceField = ringForceField();
  const Component monomer = ringMonomer(forceField);
  System system = System(forceField, SimulationBox(boxLength, boxLength - 1.0, boxLength + 1.0), false, 300.0, 1e5,
                         1.0, {}, {monomer}, {}, {molecules}, 5);
  RandomNumber random(seed);
  randomizeConfiguration(system, random);

  PolymerLinkTable& table = system.polymerLinks;
  const std::size_t count = ringTypeNames.size();
  for (std::size_t a = 0; a < count; ++a)
  {
    for (std::size_t b = a; b < count; ++b)
    {
      const std::array<std::size_t, 2> key{a, b};
      table.templates.bonds.push_back(
          {.types = {ringTypeNames[a], ringTypeNames[b]}, .type = BondType::Harmonic, .parameters = ringTemplateBond(key)});
    }
  }
  for (std::size_t a = 0; a < count; ++a)
  {
    for (std::size_t b = 0; b < count; ++b)
    {
      for (std::size_t c = a; c < count; ++c)
      {
        const std::array<std::size_t, 3> key{a, b, c};
        table.templates.bends.push_back({.types = {ringTypeNames[a], ringTypeNames[b], ringTypeNames[c]},
                                         .type = BendType::Harmonic,
                                         .parameters = ringTemplateBend(key)});
      }
    }
  }
  for (std::size_t a = 0; a < count; ++a)
  {
    for (std::size_t b = 0; b < count; ++b)
    {
      for (std::size_t c = 0; c < count; ++c)
      {
        for (std::size_t d = 0; d < count; ++d)
        {
          const std::array<std::size_t, 4> key{a, b, c, d};
          const std::array<std::size_t, 4> reversedKey{d, c, b, a};
          if (reversedKey < key) continue;
          table.templates.torsions.push_back(
              {.types = {ringTypeNames[a], ringTypeNames[b], ringTypeNames[c], ringTypeNames[d]},
               .type = TorsionType::TraPPE,
               .parameters = ringTemplateTorsion(key)});
        }
      }
    }
  }
  table.templates.resolve(forceField);
  table.scheme.rules = ringOpening();
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = relaxationSteps;
  table.currentStep = currentStep;

  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t n = 0; n < reactions; ++n)
  {
    const std::size_t a = 2 * n;
    const std::size_t b = 2 * n + 1;
    approachMolecules(system, a, 0, b, 4, bondDistance);
    const std::array<std::size_t, 2> groups{table.groupIndex(0, a, 0), table.groupIndex(0, b, 1)};
    table.apply(0, groups, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
                system.simulationBox, n < reactions / 2 ? 0 : currentStep / 2);
  }
  const std::size_t n = monomer.atoms.size();
  for (std::size_t s = 0; s < secondAdditions; ++s)
  {
    const std::size_t b = 2 * s + 1;        // the amine, bonded to C1 of molecule 2 s
    const std::size_t c = 2 * reactions + s;  // the ring it attacks
    // away from both the CH2 of the amine and its first partner
    const double3 nitrogen = atoms[n * b + 4].position;
    const double3 direction = double3::normalize(-(double3::normalize(atoms[n * b + 3].position - nitrogen) +
                                                   double3::normalize(atoms[n * (2 * s) + 0].position - nitrogen)));
    approachMolecules(system, b, 4, c, 0, bondDistance, direction);
    const std::array<std::size_t, 2> groups{table.groupIndex(0, c, 0), table.groupIndex(0, b, 1)};
    table.apply(1, groups, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
                system.simulationBox, secondStep.value_or(currentStep / 2));
  }
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  return system;
}

/// The reacted pair of 'makeRingOpeningSystem' as one molecule of a product component with the opened topology:
/// the atoms 0-4 of the attacked monomer (C1 and O retyped, the C1-O bond gone), 5-9 of the attacking one (N
/// retyped), the bond 0-9. The terms that contain a retyped atom or the new bond take the template parameters,
/// the others keep the monomer's; the 1-4 pairs of the new graph are scaled by one half.
System makeRingOpeningProduct(const System& reacted)
{
  const ForceField forceField = ringForceField();
  const std::size_t n = 10;
  const std::vector<std::size_t> types{5, 1, 6, 3, 4, 0, 1, 2, 3, 7};
  const std::set<std::size_t> retyped{0, 2, 9};
  std::vector<std::pair<std::size_t, std::size_t>> bonds{{0, 1}, {1, 2}, {0, 3}, {3, 4},
                                                         {5, 6}, {6, 7}, {7, 5}, {5, 8}, {8, 9}, {0, 9}};
  ConnectivityTable connectivity(n);
  for (const auto [a, b] : bonds)
  {
    connectivity[a, b] = true;
    connectivity[b, a] = true;
  }
  const auto neighbours = [&](std::size_t atom)
  {
    std::vector<std::size_t> result{};
    for (std::size_t k = 0; k < n; ++k)
    {
      if (connectivity[atom, k]) result.push_back(k);
    }
    return result;
  };
  const auto local = [](std::size_t atom) { return atom % 5; };
  // a term takes the template parameters when it contains a retyped atom or runs through the new bond (atoms of
  // both monomers)
  const auto fromTemplate = [&](std::span<const std::size_t> term)
  {
    return std::ranges::any_of(term, [&](std::size_t a) { return retyped.contains(a) || a / 5 != term.front() / 5; });
  };
  const auto typesOf = [&](std::span<const std::size_t> term)
  {
    std::vector<std::size_t> result{};
    for (std::size_t atom : term) result.push_back(types[atom]);
    return result;
  };

  Potentials::IntraMolecularPotentials potentials{};
  for (const auto [a, b] : bonds)
  {
    const std::array<std::size_t, 2> term{a, b};
    potentials.bonds.push_back(BondPotential(term, BondType::Harmonic,
                                             fromTemplate(term) ? ringTemplateBond(typesOf(term))
                                                                : ringMonomerBondParameters(local(a), local(b))));
  }
  for (std::size_t b = 0; b < n; ++b)
  {
    const std::vector<std::size_t> nb = neighbours(b);
    for (std::size_t i = 0; i < nb.size(); ++i)
    {
      for (std::size_t j = i + 1; j < nb.size(); ++j)
      {
        const std::array<std::size_t, 3> term{nb[i], b, nb[j]};
        std::vector<double> parameters{};
        if (fromTemplate(term))
        {
          parameters = ringTemplateBend(typesOf(term));
        }
        else
        {
          // the monomer lists the bend in one orientation; the parameters depend on the local atoms only
          const std::array<std::size_t, 3> localTerm{local(term[0]), local(term[1]), local(term[2])};
          parameters = ringMonomerBendParameters(localTerm);
        }
        potentials.bends.push_back(BendPotential(term, BendType::Harmonic, parameters));
      }
    }
  }
  for (const auto [b, c] : bonds)
  {
    for (std::size_t a : neighbours(b))
    {
      if (a == c) continue;
      for (std::size_t d : neighbours(c))
      {
        if (d == b || d == a) continue;
        const std::array<std::size_t, 4> term{a, b, c, d};
        potentials.torsions.push_back(TorsionPotential(
            term, TorsionType::TraPPE,
            fromTemplate(term) ? ringTemplateTorsion(typesOf(term)) : ringMonomerTorsionParameters()));
      }
    }
  }
  // (the explicit pair terms of a programmatic component fix the scaling of their pairs; the parameters come from
  // the force field)
  for (const std::array<std::size_t, 2>& pair : IntraMolecularExclusions::pairs14(connectivity))
  {
    potentials.vanDerWaals.push_back(VanDerWaalsPotential(pair, VDWParameters::Type::LennardJones, {50.0, 3.9}, 0.5));
    potentials.coulombs.push_back(CoulombPotential(pair, CoulombType::Coulomb, forceField.pseudoAtoms[types[pair[0]]].charge,
                                                   forceField.pseudoAtoms[types[pair[1]]].charge, 0.5));
  }

  std::span<const Atom> reactedAtoms = reacted.spanOfMoleculeAtoms();
  std::vector<Atom> beads{};
  for (std::size_t k = 0; k < n; ++k)
  {
    Atom atom = reactedAtoms[k];
    atom.type = static_cast<std::uint16_t>(types[k]);
    atom.charge = forceField.pseudoAtoms[types[k]].charge;
    atom.moleculeId = 0;
    beads.push_back(atom);
  }
  Component product = Component(forceField, "product", 400.0, 3000000.0, 0.2, beads, connectivity, potentials, 5, 21);
  product.intra14VanDerWaalsScaling = 0.5;
  product.intra14ChargeChargeScaling = 0.5;

  System system = System(forceField, reacted.simulationBox, false, 300.0, 1e5, 1.0, {}, {product}, {}, {1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  double3 com{};
  double mass = 0.0;
  for (std::size_t k = 0; k < n; ++k)
  {
    atoms[k].position = reactedAtoms[k].position;
    const double m = forceField.pseudoAtoms[types[k]].mass;
    com += m * atoms[k].position;
    mass += m;
  }
  system.moleculeData[0].centerOfMassPosition = com / mass;
  return system;
}

void expectPolymerOverlayMatchesHost(PairDevice pairDevice, System& system, const char* label)
{
  // the same device pair kernel and mesh; the molecular terms and the polymer overlay on the host (double) and
  // on the device (single precision; the overlay from the wrapped slot positions)
  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  EXPECT_FALSE(host.usesDeviceBonded());
  EXPECT_FALSE(host.usesDevicePolymerOverlay());
  const RunningEnergy hostEnergy = host.computeGradients(system, true);
  const std::vector<double3> hostGradient = gradientsOf(system);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  EXPECT_TRUE(device.usesDeviceBonded());
  ASSERT_TRUE(device.usesDevicePolymerOverlay()) << device.writeStatus();
  const RunningEnergy energy = device.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);

  const auto near = [&](double a, double b, double scale, const char* what)
  {
    EXPECT_FALSE(std::isnan(a)) << label << ": " << what;
    EXPECT_NEAR(a, b, 1e-5 * std::max(std::abs(scale), 1e-3)) << label << ": " << what;
  };
  EXPECT_NE(hostEnergy.crossLink, 0.0) << label;
  near(energy.crossLink, hostEnergy.crossLink, hostEnergy.crossLink, "cross-link");
  near(energy.bond, hostEnergy.bond, hostEnergy.bond, "bond");
  near(energy.bend, hostEnergy.bend, hostEnergy.bend, "bend");
  near(energy.torsion, hostEnergy.torsion, hostEnergy.torsion, "torsion");
  near(energy.intraVDW, hostEnergy.intraVDW, hostEnergy.intraVDW, "intra VDW");
  near(energy.intraCoul, hostEnergy.intraCoul, hostEnergy.intraCoul, "intra Coulomb");
  near(energy.moleculeMoleculeVDW, hostEnergy.moleculeMoleculeVDW, hostEnergy.moleculeMoleculeVDW, "VDW");
  near(energy.moleculeMoleculeCharge, hostEnergy.moleculeMoleculeCharge, hostEnergy.moleculeMoleculeCharge,
       "Coulomb");
  near(energy.ewald_self + energy.ewald_exclusion, hostEnergy.ewald_self + hostEnergy.ewald_exclusion,
       hostEnergy.ewald_self + hostEnergy.ewald_exclusion, "Ewald exclusion");
  near(energy.potentialEnergy(), hostEnergy.potentialEnergy(), hostEnergy.potentialEnergy(), "potential");
  EXPECT_LT(rmsDifference(gradient, hostGradient), 1e-5 * rmsNorm(hostGradient)) << label;
  EXPECT_LT(maxAbsDifference(device.molecularPressureTensor(), host.molecularPressureTensor()),
            1e-5 * maxAbs(host.molecularPressureTensor()))
      << label;

  // deterministic
  const RunningEnergy again = device.computeGradients(system, true);
  EXPECT_EQ(again.potentialEnergy(), energy.potentialEnergy()) << label;
  EXPECT_EQ(again.crossLink, energy.crossLink) << label;
  EXPECT_EQ(rmsDifference(gradientsOf(system), gradient), 0.0) << label;
}
}  // namespace

// The polymer overlay on the device has the Lennard-Jones form only: another potential on a bonded or retyped pair is
// an error, not a pair that silently has no van der Waals term.
TEST(spatial_decomposition, device_polymer_overlay_refuses_a_non_lennard_jones_pair)
{
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0, 1.6, true);
  ASSERT_GT(system.polymerLinks.numberOfBonds(), 0uz);

  PolymerOverlayTopology topology;
  EXPECT_NO_THROW(topology.build(system, system.polymerLinks));

  for (VDWParameters& parameters : system.forceField.data)
  {
    if (parameters.type == VDWParameters::Type::LennardJones) parameters.type = VDWParameters::Type::Morse;
  }
  EXPECT_THROW(topology.build(system, system.polymerLinks), std::runtime_error);
}

TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_matches_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  // all ramps complete: the bonds, bends and torsions across the polymer bonds, the overrides of the retyped
  // monomer terms, the pair corrections (excluded 1-2 / 1-3, scaled 1-4) and the stereo restraints at full strength
  {
    System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
    ASSERT_EQ(system.polymerLinks.numberOfBonds(), 26uz);
    EXPECT_FALSE(system.polymerLinks.rampsActive());
    EXPECT_FALSE(system.polymerLinks.stereoCentres.empty());
    expectPolymerOverlayMatchesHost(pairDevice, system, "complete ramps");
  }
  // mid-ramp: half of the bonds at lambda = 0.6, the other half at lambda = 0.1 (the retype corrections stay at 1)
  {
    System system = makePolymerSystem(11, 20, 6, 60, 100, 2000.0);
    EXPECT_TRUE(system.polymerLinks.rampsActive());
    expectPolymerOverlayMatchesHost(pairDevice, system, "active ramps");
  }
  // no ramp, no stereo restraint (the centres are listed but the restraint is off)
  {
    System system = makePolymerSystem(13, 12, 0, 0, 0, 0.0);
    EXPECT_EQ(system.polymerLinks.chiralForceConstant, 0.0);
    expectPolymerOverlayMatchesHost(pairDevice, system, "no ramp");
  }
}

// A scaled pair whose Coulomb factor is zero has no bare term, only the long-range part the Fourier sum counted, and
// that is finite for two sites on one point: -2 alpha / sqrt(pi) C qq, on the host. The device left it out.
TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_takes_a_scaled_pair_without_coulomb_on_one_point)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
  // (no Lennard-Jones: the two molecules that share the point are closer than it allows)
  for (VDWParameters& parameters : system.forceField.data) parameters.parameters.x = 0.0;
  system.forceField.preComputePotentialShift();

  PolymerLinkTable& table = system.polymerLinks;
  std::set<std::size_t> bonded;
  for (const PolymerLinkTable::PairCorrection& pair : table.pairCorrections)
    for (const std::uint32_t atom : pair.atoms) bonded.insert(atom / 5uz);
  std::vector<std::uint32_t> free;
  for (std::uint32_t m = 0; m < system.moleculeData.size(); ++m)
    if (!bonded.contains(m)) free.push_back(m);
  ASSERT_GE(free.size(), 2uz);
  // the second molecule is the mirror image of the first in the end atom that they share
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const std::uint32_t first = 5 * free[0], second = 5 * free[1];
  const double3 shared = atoms[first + 3].position;
  for (std::uint32_t i = 0; i < 5; ++i) atoms[second + i].position = 2.0 * shared - atoms[first + i].position;
  system.moleculeData[free[1]].centerOfMassPosition = 2.0 * shared - system.moleculeData[free[0]].centerOfMassPosition;

  PolymerLinkTable::PairCorrection correction;
  correction.atoms = {first + 3, second + 3};
  correction.counted = PolymerLinkTable::PairState::Full;
  correction.wanted = PolymerLinkTable::PairState::Scaled;
  correction.wantedScaling = {0.0, 0.0, true};
  correction.listed = false;
  table.pairCorrections.push_back(correction);
  std::vector<std::array<std::uint32_t, 2>> unlisted;
  for (const PolymerLinkTable::PairCorrection& pair : table.pairCorrections)
    if (!pair.listed) unlisted.push_back(pair.atoms);
  table.unlisted = PairListExclusions::fromPairs(atoms.size(), unlisted);

  expectPolymerOverlayMatchesHost(pairDevice, system, "scaled pair on one point");
}

// A cut-off change (automatic cut-offs follow the cell in NPT) re-derives the Lennard-Jones shifts, which the device
// polymer overlay bakes into its pair corrections: the overlay is built again, as the bonded topology is. It kept the
// shifts of the old cut-off.
TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_follows_a_cutoff_change)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
  // shifted Lennard-Jones: the shift is what follows the cut-off
  std::fill(system.forceField.shiftPotentials.begin(), system.forceField.shiftPotentials.end(), true);
  system.forceField.preComputePotentialShift();

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  ASSERT_TRUE(device.usesDevicePolymerOverlay()) << device.writeStatus();
  const RunningEnergy before = device.computeGradients(system, true);

  system.forceField.cutOffMoleculeVDW -= 1.5;
  system.forceField.preComputePotentialShift();
  const RunningEnergy changed = device.computeGradients(system, true);

  SpatialDecompositionForceEngine fresh(settings);
  fresh.initialize(system);
  const RunningEnergy expected = fresh.computeGradients(system, true);
  EXPECT_NEAR(changed.crossLink, expected.crossLink, 1e-6 * std::abs(expected.crossLink));
  EXPECT_NEAR(changed.intraVDW, expected.intraVDW, 1e-6 * std::abs(expected.intraVDW) + 1e-6);
  EXPECT_NEAR(changed.potentialEnergy(), expected.potentialEnergy(), 1e-6 * std::abs(expected.potentialEnergy()));
  // the cut-off change moved the overlay's pair corrections
  EXPECT_GT(std::abs(expected.intraVDW - before.intraVDW), 1e-4 * std::abs(expected.intraVDW));
}

// The overlay without the Fourier sum: its scaled pairs are their scaled real-space term and its excluded pairs carry
// no correction, on the host. The device overlay used to remove a long-range part that no sum had counted.
TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_without_the_fourier_sum_matches_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0, 1.6, true);
  system.forceField.omitEwaldFourier = true;
  ASSERT_TRUE(system.forceField.useCharge);
  ASSERT_FALSE(system.forceField.usesEwaldFourier());
  expectPolymerOverlayMatchesHost(pairDevice, system, "no Fourier sum");
}

// The overlay's scaled pairs beyond the switching distance follow the switch as well; the device overlay evaluated
// them as plain shifted Lennard-Jones.
TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_switches_the_scaled_pairs_as_the_host)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
  system.forceField.setTruncationMethod(ForceField::TruncationMethod::Switched, 3.0);
  expectPolymerOverlayMatchesHost(pairDevice, system, "switched scaled pairs");
}

// A retyping that charges an atom which is uncharged in the monomer: the scaled (1-4) pair (side, 3) has no Coulomb
// interaction in the monomer and a scaled one (plus the Ewald exclusion of its Fourier part) once the side bead is
// retyped. The device bonded terms are instanced per component: the Coulomb term of a scaled pair of a reactive
// component must exist even when the monomer's atoms are uncharged, and read the current charges.
TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_follows_a_retyping_that_charges_an_atom)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";

  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0, 1.6, true);
  ASSERT_EQ(system.polymerLinks.numberOfBonds(), 26uz);

  // the monomer's side bead is uncharged and of its own type; the reacted molecules carry charged side beads and
  // stay neutral
  const Component& component = system.components[0];
  EXPECT_EQ(component.atoms[4].charge, 0.0);
  EXPECT_EQ(system.forceField.pseudoAtoms[component.atoms[4].type].charge, 0.0);
  std::size_t chargedSides = 0;
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  for (const Molecule& molecule : system.moleculeData)
  {
    const std::span<const Atom> moleculeAtoms = atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    double net = 0.0;
    for (const Atom& atom : moleculeAtoms) net += atom.charge;
    EXPECT_NEAR(net, 0.0, 1e-12);
    if (moleculeAtoms[4].charge != 0.0) ++chargedSides;
  }
  EXPECT_EQ(chargedSides, 2uz * (20 + 6));

  expectPolymerOverlayMatchesHost(pairDevice, system, "charged side");
}

// A reaction retypes the head (CH3 -> CH2_bb) and the tail (CH2 -> CH_bb) of a group, which changes their masses.
// 'PolymerLinkTable::updateMoleculeMass' sets the molecule mass from the current types; the atom masses of the
// integrators (kinetic energy, centre-of-mass velocity, velocity initialization) must follow the same types, so
// that the momentum of a molecule relative to its centre of mass vanishes and the atom masses add up to the
// molecule mass.
TEST(spatial_decomposition, polymer_retyped_atom_masses_follow_the_current_types)
{
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
  ASSERT_EQ(system.polymerLinks.numberOfBonds(), 26uz);
  const Component& component = system.components[0];
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();

  std::size_t reacted = 0;
  for (const Molecule& molecule : system.moleculeData)
  {
    const std::span<const Atom> moleculeAtoms = atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    double current = 0.0, defined = 0.0;
    for (std::size_t i = 0; i < moleculeAtoms.size(); ++i)
    {
      EXPECT_DOUBLE_EQ(component.atomMass(i, moleculeAtoms[i]),
                       system.forceField.pseudoAtoms[moleculeAtoms[i].type].mass);
      current += component.atomMass(i, moleculeAtoms[i]);
      defined += component.definedAtoms[i].second;
    }
    EXPECT_NEAR(current, molecule.mass, 1e-12);
    EXPECT_NEAR(1.0 / current, molecule.invMass, 1e-15);
    if (std::abs(current - defined) > 1e-9) ++reacted;
  }
  EXPECT_EQ(reacted, 2uz * (20 + 6));
  EXPECT_NEAR(component.totalMass, 3.0 * 15.03452 + 2.0 * 14.02658, 1e-9);

  RandomNumber random(31);
  Integrators::initializeVelocities(random, system.moleculeData, system.spanOfMoleculeAtoms(),
                                    system.spanOfMoleculeDynamics(), system.components, system.temperature);
  Integrators::updateCenterOfMassAndQuaternionVelocities(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                         system.spanOfMoleculeDynamics(), system.components, {});
  const std::span<const AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  double kinetic = 0.0;
  for (const Molecule& molecule : system.moleculeData)
  {
    double3 relativeMomentum{};
    for (std::size_t i = 0; i < molecule.numberOfAtoms; ++i)
    {
      const double mass = system.forceField.pseudoAtoms[atoms[molecule.atomIndex + i].type].mass;
      const double3 velocity = dynamics[molecule.atomIndex + i].velocity;
      relativeMomentum += mass * (velocity - molecule.velocity);
      kinetic += 0.5 * mass * double3::dot(velocity, velocity);
    }
    EXPECT_NEAR(relativeMomentum.length(), 0.0, 1e-12);
  }
  EXPECT_NEAR(Integrators::computeTranslationalKineticEnergy(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                             system.spanOfMoleculeDynamics(), system.components),
              kinetic, 1e-10 * kinetic);
}

TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_follows_the_ramp_and_new_bonds)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System system = makePolymerSystem(17, 16, 4, 20, 100, 2000.0);

  SpatialDecompositionSettings hostSettings = settingsFor(4, 1.5, 0.5);
  hostSettings.pairDevice = pairDevice;
  hostSettings.deviceBonded = false;
  SpatialDecompositionForceEngine host(hostSettings);
  host.initialize(system);
  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine device(settings);
  device.initialize(system);
  ASSERT_TRUE(device.usesDevicePolymerOverlay()) << device.writeStatus();

  const auto compare = [&](const char* label)
  {
    const RunningEnergy hostEnergy = host.computeGradients(system, true);
    const std::vector<double3> hostGradient = gradientsOf(system);
    const RunningEnergy energy = device.computeGradients(system, true);
    EXPECT_NEAR(energy.crossLink, hostEnergy.crossLink, 1e-5 * std::abs(hostEnergy.crossLink)) << label;
    EXPECT_NEAR(energy.potentialEnergy(), hostEnergy.potentialEnergy(), 1e-5 * std::abs(hostEnergy.potentialEnergy()))
        << label;
    EXPECT_LT(rmsDifference(gradientsOf(system), hostGradient), 1e-5 * rmsNorm(hostGradient)) << label;
    return hostEnergy.crossLink;
  };

  // the ramp advances with the step the driver sets (the lambda buffer is rewritten, the topology stays)
  const double start = compare("step 20");
  system.polymerLinks.currentStep = 70;
  const double later = compare("step 70");
  EXPECT_GT(std::abs(later), std::abs(start));
  system.polymerLinks.currentStep = 500;
  compare("step 500");

  // a reaction: two more molecules react (retyping, a new bond), the driver's topologyChanged() on both engines
  PolymerLinkTable& table = system.polymerLinks;
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  const std::size_t a = 40;
  const std::size_t b = 41;
  approachMolecules(system, a, 1, b, 0);
  const std::array<std::size_t, 1> initiated{a};
  table.apply(0, initiated, {}, {}, system.forceField, system.components, atoms,
              std::span<Molecule>(system.moleculeData), system.simulationBox, 500);
  const std::array<std::size_t, 2> pair{a, b};
  const std::array<std::int8_t, 1> chirality{1};
  const std::array<std::int8_t, 1> next{0};
  table.apply(1, pair, chirality, next, system.forceField, system.components, atoms,
              std::span<Molecule>(system.moleculeData), system.simulationBox, 500);
  table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  host.topologyChanged(system);
  device.topologyChanged(system);
  system.polymerLinks.currentStep = 560;
  compare("after the reaction");
  system.polymerLinks.currentStep = 2000;
  compare("after the reaction, ramp complete");
}

// The pairs a polymer bond excludes (1-2 and 1-3 through the bond) are left out of the pair lists and the overlay
// supplies their whole ramped value, lambda value(wanted) + (1 - lambda) value(counted); with the pairs in the
// lists and the overlay adding lambda (value(wanted) - value(counted)) the total is the same in exact arithmetic
// (the difference is the single-precision cancellation of the 1e8 K/A repulsion of the bonded pairs, which gave
// the device pair kernel a net force per bond). Host engine, double precision, with and without ramps.
TEST(spatial_decomposition, engine_polymer_unlisted_pairs_match_the_listed_formulation)
{
  for (const std::uint64_t currentStep : {1000uz, 60uz})
  {
    System system = makePolymerSystem(7, 20, 6, currentStep, 100, 2000.0);
    PolymerLinkTable& table = system.polymerLinks;
    ASSERT_FALSE(table.unlisted.empty());
    std::size_t unlistedCount = 0;
    for (const PolymerLinkTable::PairCorrection& pair : table.pairCorrections)
    {
      if (pair.listed) continue;
      ++unlistedCount;
      // the first entry of the chain of a pair the lists held at full strength that the topology excludes
      EXPECT_EQ(pair.counted, PolymerLinkTable::PairState::Full);
      EXPECT_TRUE(table.unlisted.contains(pair.atoms[0], pair.atoms[1]));
      EXPECT_TRUE(table.unlisted.contains(pair.atoms[1], pair.atoms[0]));
    }
    EXPECT_EQ(unlistedCount, table.unlisted.partner.size() / 2);
    // the bond itself is among them
    for (const PolymerLinkTable::LinkBondTerm& bond : table.linkBonds)
    {
      EXPECT_TRUE(table.unlisted.contains(bond.atoms[0], bond.atoms[1]));
    }

    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = PairDevice::CPU;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    const RunningEnergy energy = engine.computeGradients(system, true);
    const std::vector<double3> gradient = gradientsOf(system);
    const double3x3 pressure = engine.molecularPressureTensor();

    // the listed formulation: every pair in the lists, the overlay the difference
    for (PolymerLinkTable::PairCorrection& pair : table.pairCorrections) pair.listed = true;
    table.unlisted = PairListExclusions{};
    SpatialDecompositionForceEngine reference(settings);
    reference.initialize(system);
    const RunningEnergy referenceEnergy = reference.computeGradients(system, true);
    const std::vector<double3> referenceGradient = gradientsOf(system);

    const auto near = [&](double a, double b, const char* what)
    { EXPECT_NEAR(a, b, 1e-9 * std::max(std::abs(b), 1.0)) << what << " at step " << currentStep; };
    near(energy.potentialEnergy(), referenceEnergy.potentialEnergy(), "potential");
    near(energy.moleculeMoleculeVDW, referenceEnergy.moleculeMoleculeVDW, "VDW");
    near(energy.moleculeMoleculeCharge, referenceEnergy.moleculeMoleculeCharge, "Coulomb");
    near(energy.ewald_exclusion, referenceEnergy.ewald_exclusion, "Ewald exclusion");
    near(energy.crossLink, referenceEnergy.crossLink, "cross-link");
    EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-9 * rmsNorm(referenceGradient)) << currentStep;
    EXPECT_LT(maxAbsDifference(pressure, reference.molecularPressureTensor()),
              1e-9 * maxAbs(reference.molecularPressureTensor()))
        << currentStep;
  }
}

// The pair sums of the host (the total energy of the system, the gradients of its integrators, its molecular
// pressure) know no 'unlisted' table: they count every pair of two molecules, the pairs across a polymer bond
// included, and the overlay added to them is the difference for those pairs as well. With the whole value of an
// unlisted pair added on top of the host sums, the pairs a polymer bond excludes were counted at full strength: the
// host total has to be that of the engine, whose pair lists leave them out. And two bonded atoms at the bond length
// are no overlap: the total energy reported one for every configuration (and stopped short of its sum).
TEST(spatial_decomposition, host_polymer_energy_does_not_count_the_unlisted_pairs_twice)
{
  for (const std::uint64_t currentStep : {1000uz, 60uz})
  {
    System system = makePolymerSystem(7, 20, 6, currentStep, 100, 2000.0);
    ASSERT_FALSE(system.polymerLinks.unlisted.empty());
    const RunningEnergy host = system.computeTotalEnergies();
    bool overlap = false;
    const RunningEnergy hostWithOverlapTest = system.computeTotalEnergies(&overlap);
    EXPECT_FALSE(overlap) << "step " << currentStep;
    EXPECT_NEAR(hostWithOverlapTest.potentialEnergy(), host.potentialEnergy(),
                1e-9 * std::max(std::abs(host.potentialEnergy()), 1.0))
        << "step " << currentStep;

    SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
    settings.pairDevice = PairDevice::CPU;
    SpatialDecompositionForceEngine engine(settings);
    engine.initialize(system);
    const RunningEnergy engineEnergy = engine.computeGradients(system, true);
    EXPECT_NEAR(host.potentialEnergy(), engineEnergy.potentialEnergy(),
                1e-6 * std::max(std::abs(engineEnergy.potentialEnergy()), 1.0))
        << "host against engine at step " << currentStep;

    // a pair the topology does not exclude, brought on top of each other, is an overlap as before
    std::span<Atom> atoms = system.spanOfMoleculeAtoms();
    std::size_t other = 1;
    while (other < atoms.size() &&
           (atoms[other].moleculeId == atoms[0].moleculeId ||
            system.polymerLinks.unlisted.contains(0u, static_cast<std::uint32_t>(other))))
    {
      ++other;
    }
    ASSERT_LT(other, atoms.size());
    atoms[other].position = atoms[0].position + double3(0.3, 0.0, 0.0);
    overlap = false;
    (void)system.computeTotalEnergies(&overlap);
    EXPECT_TRUE(overlap) << "step " << currentStep;
  }
}

// A broken bond ('BreakBonds' of a reaction rule): the bond and the bends and torsions of the molecule through it
// are overridden to zero, the connectivity the overlay follows loses the bond, and the pairs the molecule's
// exclusions withhold that the new topology no longer excludes receive their interaction. With the ramp complete
// the reacted pair has to have the energy and the gradients of one molecule with the product topology.
TEST(spatial_decomposition, engine_polymer_broken_bond_matches_the_product_topology)
{
  System system = makeRingOpeningSystem(5, 2, 1, 1000, 100);
  PolymerLinkTable& table = system.polymerLinks;
  ASSERT_EQ(table.numberOfBonds(), 1uz);
  ASSERT_EQ(table.numberOfBrokenBonds(), 1uz);
  EXPECT_FALSE(table.rampsActive());
  EXPECT_EQ(table.brokenBonds[0].a.atomIndex, 0u);
  EXPECT_EQ(table.brokenBonds[0].b.atomIndex, 2u);

  // the connectivity: C1 (atom 0) lost the oxygen (2) and gained the amine nitrogen of the other molecule (9)
  const std::vector<std::uint32_t> neighbours = table.neighboursOf(0, system.components);
  EXPECT_FALSE(std::ranges::contains(neighbours, 2u));
  EXPECT_TRUE(std::ranges::contains(neighbours, 1u));
  EXPECT_TRUE(std::ranges::contains(neighbours, 3u));
  EXPECT_TRUE(std::ranges::contains(neighbours, 9u));
  EXPECT_FALSE(std::ranges::contains(table.neighboursOf(2, system.components), 0u));

  // the terms switched off: the bond, the bends 1-2-0, 2-0-1, 3-0-2 and the torsions 3-0-2-1, 4-3-0-2
  std::size_t removedBonds = 0, removedBends = 0, removedTorsions = 0;
  for (const PolymerLinkTable::OverrideBondTerm& term : table.overrideBonds)
  {
    if (term.replacement.type != BondType::None) continue;
    ++removedBonds;
    EXPECT_EQ(std::min(term.atoms[0], term.atoms[1]), 0u);
    EXPECT_EQ(std::max(term.atoms[0], term.atoms[1]), 2u);
  }
  for (const PolymerLinkTable::OverrideBendTerm& term : table.overrideBends)
  {
    if (term.replacement.type == BendType::Fixed) ++removedBends;
  }
  for (const PolymerLinkTable::OverrideTorsionTerm& term : table.overrideTorsions)
  {
    if (term.replacement.type == TorsionType::Fixed) ++removedTorsions;
  }
  EXPECT_EQ(removedBonds, 1uz);
  EXPECT_EQ(removedBends, 3uz);
  EXPECT_EQ(removedTorsions, 2uz);
  // no bend or torsion of the new bond runs through the broken one (the oxygen is reached through C2 only:
  // the torsion O-C2-C1-N exists, O-C1-N does not)
  const auto throughBroken = [](std::span<const std::uint32_t> atoms)
  {
    for (std::size_t i = 0; i + 1 < atoms.size(); ++i)
    {
      if ((atoms[i] == 0u && atoms[i + 1] == 2u) || (atoms[i] == 2u && atoms[i + 1] == 0u)) return true;
    }
    return false;
  };
  bool oxygenTorsion = false;
  for (const PolymerLinkTable::LinkBendTerm& term : table.linkBends)
  {
    EXPECT_FALSE(throughBroken(term.atoms)) << "bend through the broken bond";
    EXPECT_FALSE(std::ranges::contains(term.atoms, 2u)) << "bend O-C1-N";
  }
  for (const PolymerLinkTable::LinkTorsionTerm& term : table.linkTorsions)
  {
    EXPECT_FALSE(throughBroken(term.atoms)) << "torsion through the broken bond";
    if (std::ranges::contains(term.atoms, 2u)) oxygenTorsion = true;
  }
  EXPECT_TRUE(oxygenTorsion);

  // the released pairs: the linker - oxygen (3, 2) was 1-3 (excluded) and is 1-4 now; the oxygen - nitrogen (2, 4)
  // was 1-4 (scaled) and is 1-5 now; C1 - O (0, 2) is 1-3 through C2 and stays excluded
  bool linkerOxygen = false, oxygenNitrogen = false;
  for (const PolymerLinkTable::PairCorrection& pair : table.pairCorrections)
  {
    EXPECT_NE(pair.atoms, (std::array<std::uint32_t, 2>{0u, 2u}));
    if (pair.atoms == std::array<std::uint32_t, 2>{2u, 3u})
    {
      linkerOxygen = true;
      EXPECT_EQ(pair.counted, PolymerLinkTable::PairState::Excluded);
      EXPECT_EQ(pair.wanted, PolymerLinkTable::PairState::Scaled);
      EXPECT_TRUE(pair.listed);
    }
    if (pair.atoms == std::array<std::uint32_t, 2>{2u, 4u})
    {
      oxygenNitrogen = true;
      EXPECT_EQ(pair.counted, PolymerLinkTable::PairState::Scaled);
      EXPECT_EQ(pair.wanted, PolymerLinkTable::PairState::Full);
      EXPECT_TRUE(pair.listed);
    }
  }
  EXPECT_TRUE(linkerOxygen);
  EXPECT_TRUE(oxygenNitrogen);

  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = PairDevice::CPU;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(system);
  const RunningEnergy energy = engine.computeGradients(system, true);
  const std::vector<double3> gradient = gradientsOf(system);
  EXPECT_NE(energy.crossLink, 0.0);

  System product = makeRingOpeningProduct(system);
  SpatialDecompositionForceEngine reference(settings);
  reference.initialize(product);
  const RunningEnergy referenceEnergy = reference.computeGradients(product, true);
  const std::vector<double3> referenceGradient = gradientsOf(product);
  EXPECT_EQ(referenceEnergy.crossLink, 0.0);
  EXPECT_NEAR(energy.potentialEnergy(), referenceEnergy.potentialEnergy(),
              1e-8 * std::max(std::abs(referenceEnergy.potentialEnergy()), 1.0));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-8 * rmsNorm(referenceGradient));

  // the overlay is not a no-op: without the released pairs and the removed terms the energy differs
  System untouched = makeRingOpeningSystem(5, 2, 1, 1000, 100);
  PolymerLinkTable& partial = untouched.polymerLinks;
  std::erase_if(partial.overrideBonds, [](const auto& t) { return t.replacement.type == BondType::None; });
  std::erase_if(partial.overrideBends, [](const auto& t) { return t.replacement.type == BendType::Fixed; });
  std::erase_if(partial.overrideTorsions, [](const auto& t) { return t.replacement.type == TorsionType::Fixed; });
  std::erase_if(partial.pairCorrections, [](const auto& p) { return p.counted == PolymerLinkTable::PairState::Excluded; });
  SpatialDecompositionForceEngine partialEngine(settings);
  partialEngine.initialize(untouched);
  const RunningEnergy partialEnergy = partialEngine.computeGradients(untouched, true);
  EXPECT_GT(std::abs(partialEnergy.potentialEnergy() - referenceEnergy.potentialEnergy()),
            1e-3 * std::abs(referenceEnergy.potentialEnergy()));
}

namespace
{
/// A charged dimer (+0.4 / -0.4, Lennard-Jones sites) whose bond a dissociation ('BreakBonds' alone) broke at step
/// 0, its ramp complete: two independent fragments of one molecule, 4 Angstrom apart at the minimum image. The
/// tail is stored 'tailShift' box lengths along x from there (the same system in another stored geometry).
System makeDissociatedDimerSystem(double tailShift)
{
  ForceField forceField = ForceField(
      {{"CH3", false, 15.03452, 0.4, 0.0, 6, false}, {"CH2", false, 14.02658, -0.4, 0.0, 6, false}},
      {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.32;
  forceField.numberOfWaveVectors = int3(20, 20, 20);
  forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  forceField.reciprocalIntegerCutOffSquared = 400;

  ConnectivityTable connectivityTable(2);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  Potentials::IntraMolecularPotentials potentials{};
  // a soft bond: its removal by the overlay cancels the stretched bond of the stored geometry in single precision
  // on the device as well
  potentials.bonds.push_back(BondPotential({0, 1}, BondType::Harmonic, {100.0, 1.54}));
  Component dimer = Component(forceField, "dimer", 425.0, 3796000.0, 0.199,
                              {Atom({0.0, 0.0, 0.0}, 0.4, 1.0, 0, 0, 0, false, false),
                               Atom({1.54, 0.0, 0.0}, -0.4, 1.0, 0, 1, 0, false, false)},
                              connectivityTable, potentials, 5, 21);
  dimer.reactiveGroups.push_back(
      ReactiveGroup{.type = "pair", .atoms = {{"head", 0}, {"tail", 1}}, .initialState = "intact"});

  const double boxLength = 30.0;
  System system = System(forceField, SimulationBox(boxLength, boxLength, boxLength), false, 300.0, 1e5, 1.0, {},
                         {dimer}, {}, {1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(13.0, 15.0, 15.0);
  atoms[1].position = double3(17.0 + tailShift * boxLength, 15.3, 14.8);

  ReactionRule dissociation{};
  dissociation.name = "dissociation";
  dissociation.reactants = {{.label = "D", .type = "pair", .state = "intact"}};
  dissociation.products = {{.state = "split"}};
  dissociation.breakBonds = {{RoleRef{"D", "head"}, RoleRef{"D", "tail"}}};
  PolymerLinkTable& table = system.polymerLinks;
  table.scheme.rules = {dissociation};
  table.scheme.resolve(system.components, forceField);
  table.activate(system.components, system.numberOfMoleculesPerComponent);
  table.relaxationSteps = 100;
  table.currentStep = 1000;
  const std::array<std::size_t, 1> group{table.groupIndex(0, 0, 0)};
  table.apply(0, group, {}, {}, forceField, system.components, atoms, std::span<Molecule>(system.moleculeData),
              system.simulationBox, 0);
  table.rebuild(forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  return system;
}
}  // namespace

// The fragments of a molecule split by a broken bond are independent: storing one of them a box vector away changes
// nothing but the stored geometry. Their pair was completed at the stored separation, where it lost its interaction
// once the fragments were more than half a box apart while their minimum images stayed close. It is at the
// minimum image now, like the pairs of the pair lists; the exclusion it replaces stays at the stored separation,
// where the intramolecular exclusion took it.
TEST(spatial_decomposition, engine_polymer_dissociated_fragments_interact_at_the_minimum_image)
{
  System near = makeDissociatedDimerSystem(0.0);
  System far = makeDissociatedDimerSystem(1.0);
  ASSERT_EQ(near.polymerLinks.numberOfBrokenBonds(), 1uz);
  ASSERT_EQ(near.polymerLinks.pairCorrections.size(), 1uz);
  EXPECT_EQ(near.polymerLinks.pairCorrections[0].counted, PolymerLinkTable::PairState::Excluded);
  EXPECT_EQ(near.polymerLinks.pairCorrections[0].wanted, PolymerLinkTable::PairState::Full);
  EXPECT_FALSE(near.polymerLinks.rampsActive());

  // the host sums (exact Ewald)
  const RunningEnergy nearTotal = near.computeTotalEnergies();
  const RunningEnergy farTotal = far.computeTotalEnergies();
  ASSERT_LT(nearTotal.moleculeMoleculeCharge, -100.0);
  ASSERT_LT(nearTotal.moleculeMoleculeVDW, -10.0);
  EXPECT_NEAR(farTotal.moleculeMoleculeVDW, nearTotal.moleculeMoleculeVDW,
              1e-8 * std::abs(nearTotal.moleculeMoleculeVDW));
  EXPECT_NEAR(farTotal.potentialEnergy(), nearTotal.potentialEnergy(), 1e-6 * std::abs(nearTotal.potentialEnergy()));

  // the engine on the host
  SpatialDecompositionForceEngine nearEngine(settingsFor(1, 1.5, 0.5));
  nearEngine.initialize(near);
  const RunningEnergy nearEnergy = nearEngine.computeGradients(near, false);
  const std::vector<double3> nearGradient = gradientsOf(near);
  SpatialDecompositionForceEngine farEngine(settingsFor(1, 1.5, 0.5));
  farEngine.initialize(far);
  const RunningEnergy farEnergy = farEngine.computeGradients(far, false);
  const std::vector<double3> farGradient = gradientsOf(far);
  EXPECT_NEAR(farEnergy.potentialEnergy(), nearEnergy.potentialEnergy(), 1e-6 * std::abs(nearEnergy.potentialEnergy()));
  EXPECT_LT(rmsDifference(farGradient, nearGradient), 1e-6 * rmsNorm(nearGradient));
}

// The same on the device: the pair correction of the overlay kernel takes the full pair at the minimum image and
// the exclusion at the stored separation (as the bonded kernel does).
TEST_P(SpatialDecompositionDevice, engine_device_polymer_dissociated_fragments_interact_at_the_minimum_image)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  System near = makeDissociatedDimerSystem(0.0);
  SpatialDecompositionForceEngine host(settingsFor(1, 1.5, 0.5));
  host.initialize(near);
  const RunningEnergy expected = host.computeGradients(near, false);
  const std::vector<double3> expectedGradient = gradientsOf(near);

  System far = makeDissociatedDimerSystem(1.0);
  SpatialDecompositionSettings settings = settingsFor(1, 1.5, 0.5);
  settings.pairDevice = pairDevice;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(far);
  ASSERT_TRUE(engine.usesDevicePolymerOverlay());
  const RunningEnergy energy = engine.computeGradients(far, false);
  const std::vector<double3> gradient = gradientsOf(far);
  EXPECT_NEAR(energy.potentialEnergy(), expected.potentialEnergy(), 1e-5 * std::abs(expected.potentialEnergy()));
  EXPECT_LT(rmsDifference(gradient, expectedGradient), 1e-5 * rmsNorm(expectedGradient));
}

// A second bond at an atom of an earlier bond: the pairs of the earlier bond are within three bonds of the new one
// as well, but their treatment does not change, so they keep the ramp of the earlier bond (a restarted ramp would
// switch the full repulsion of two atoms at the bond length back on). The pair corrections form chains in the
// order of the events, and at the step of the second reaction (its ramp at zero) the energy and the forces are
// those of the system with the first reaction only.
TEST(spatial_decomposition, engine_polymer_second_addition_keeps_the_ramps_of_the_first_bond)
{
  // molecules 0-1 and 2-3 pair up (at step 0 and 30); molecule 1's amine (atom 9), bonded to C1 of molecule 0
  // (atom 0) at step 0, also bonds to C1 of molecule 4 (atom 20) at step 30; the ramps take 100 steps
  System system = makeRingOpeningSystem(5, 5, 2, 60, 100, 1.5, 40.0, 1, 30);
  PolymerLinkTable& table = system.polymerLinks;
  ASSERT_EQ(table.numberOfBonds(), 3uz);
  ASSERT_EQ(table.numberOfBrokenBonds(), 3uz);
  EXPECT_EQ(table.bonds[0].formedAtStep, 0u);
  EXPECT_EQ(table.bonds[2].formedAtStep, 30u);
  EXPECT_NEAR(table.rampFactor(0), 0.6, 1e-12);
  EXPECT_NEAR(table.rampFactor(30), 0.3, 1e-12);

  std::map<std::array<std::uint32_t, 2>, std::vector<PolymerLinkTable::PairCorrection>> chains{};
  for (const PolymerLinkTable::PairCorrection& pair : table.pairCorrections) chains[pair.atoms].push_back(pair);
  for (const auto& [key, chain] : chains)
  {
    for (std::size_t i = 0; i < chain.size(); ++i)
    {
      // an entry changes the treatment, continues the previous one, and only the first may be the unlisted form
      EXPECT_FALSE(chain[i].wanted == chain[i].counted &&
                   chain[i].wantedScaling.scalingVDW == chain[i].countedScaling.scalingVDW &&
                   chain[i].wantedScaling.scalingCoulomb == chain[i].countedScaling.scalingCoulomb)
          << "pair " << key[0] << "-" << key[1];
      if (i > 0)
      {
        EXPECT_GT(chain[i].step, chain[i - 1].step) << "pair " << key[0] << "-" << key[1];
        EXPECT_EQ(chain[i].counted, chain[i - 1].wanted) << "pair " << key[0] << "-" << key[1];
        EXPECT_TRUE(chain[i].listed) << "pair " << key[0] << "-" << key[1];
      }
    }
  }
  const auto chainOf = [&](std::uint32_t a, std::uint32_t b) -> const std::vector<PolymerLinkTable::PairCorrection>&
  { return chains[std::array<std::uint32_t, 2>{a, b}]; };
  // the first bond's own pair and its 1-3 pairs keep the step of the first bond
  ASSERT_EQ(chainOf(0u, 9u).size(), 1uz);
  EXPECT_EQ(chainOf(0u, 9u)[0].step, 0u);
  EXPECT_EQ(chainOf(0u, 9u)[0].wanted, PolymerLinkTable::PairState::Excluded);
  EXPECT_FALSE(chainOf(0u, 9u)[0].listed);
  ASSERT_EQ(chainOf(1u, 9u).size(), 1uz);  // C2 of molecule 0 - N
  EXPECT_EQ(chainOf(1u, 9u)[0].step, 0u);
  ASSERT_EQ(chainOf(0u, 8u).size(), 1uz);  // C1 of molecule 0 - CH2 of the amine
  EXPECT_EQ(chainOf(0u, 8u)[0].step, 0u);
  // the second bond's pairs have its step, among them C1 - N - C1 (1-3 through the nitrogen)
  ASSERT_EQ(chainOf(9u, 20u).size(), 1uz);
  EXPECT_EQ(chainOf(9u, 20u)[0].step, 30u);
  EXPECT_FALSE(chainOf(9u, 20u)[0].listed);
  ASSERT_EQ(chainOf(0u, 20u).size(), 1uz);
  EXPECT_EQ(chainOf(0u, 20u)[0].step, 30u);
  EXPECT_EQ(chainOf(0u, 20u)[0].wanted, PolymerLinkTable::PairState::Excluded);
  EXPECT_EQ(chainOf(0u, 20u)[0].counted, PolymerLinkTable::PairState::Full);

  // the overrides of the terms of molecule 1 that contain the nitrogen (retyped at step 0; the second addition
  // changes the state of its group again but not its type) keep the step of the first reaction
  ASSERT_EQ(table.retypings.size(), 6uz);  // C1 and O of molecules 0 and 2, N of molecules 1 and 3
  std::size_t nitrogenOverrides = 0;
  for (const PolymerLinkTable::OverrideBendTerm& term : table.overrideBends)
  {
    if (!std::ranges::contains(term.atoms, 9u)) continue;
    ++nitrogenOverrides;
    EXPECT_EQ(term.step, 0u);
  }
  EXPECT_GT(nitrogenOverrides, 0uz);

  // at the step of the second addition its ramp is zero: the same energy and forces as without it (the same
  // positions: the fifth molecule is placed the same way, and the second rule does not retype)
  System both = makeRingOpeningSystem(5, 5, 2, 30, 100, 1.5, 40.0, 1, 30);
  System without = makeRingOpeningSystem(5, 5, 2, 30, 100);
  {
    std::span<const Atom> placed = both.spanOfMoleculeAtoms();
    std::span<Atom> atoms = without.spanOfMoleculeAtoms();
    ASSERT_EQ(placed.size(), atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      atoms[i].position = placed[i].position;
      EXPECT_EQ(atoms[i].type, placed[i].type);
    }
    without.moleculeData[4].centerOfMassPosition = both.moleculeData[4].centerOfMassPosition;
  }
  EXPECT_EQ(both.polymerLinks.rampFactor(30), 0.0);
  SpatialDecompositionSettings settings = settingsFor(4, 1.5, 0.5);
  settings.pairDevice = PairDevice::CPU;
  SpatialDecompositionForceEngine engine(settings);
  engine.initialize(both);
  const RunningEnergy energy = engine.computeGradients(both, true);
  const std::vector<double3> gradient = gradientsOf(both);
  SpatialDecompositionForceEngine reference(settings);
  reference.initialize(without);
  const RunningEnergy referenceEnergy = reference.computeGradients(without, true);
  const std::vector<double3> referenceGradient = gradientsOf(without);
  EXPECT_NEAR(energy.potentialEnergy(), referenceEnergy.potentialEnergy(),
              1e-8 * std::max(std::abs(referenceEnergy.potentialEnergy()), 1.0));
  EXPECT_LT(rmsDifference(gradient, referenceGradient), 1e-8 * rmsNorm(referenceGradient));
}

TEST(spatial_decomposition, polymer_ramp_work_is_kept_out_of_the_conserved_energy_drift)
{
  // one bond formed at step 50 with a 100-step ramp, the table at step 100; the table's step is moved by
  // hand to play the bookkeeping of the MD driver through the ramp, its end, and a later reaction
  System system = makeRingOpeningSystem(5, 2, 1, 100, 100);
  PolymerLinkTable& table = system.polymerLinks;
  ASSERT_TRUE(table.activated);
  ASSERT_EQ(table.bonds[0].formedAtStep, 50u);
  ASSERT_TRUE(table.rampsActive());

  system.runningEnergies = RunningEnergy{};
  system.runningEnergies.moleculeMoleculeVDW = -5.0e4;
  system.runningEnergies.translationalKineticEnergy = 2.0e4;
  system.resetConservedEnergyBookkeeping();
  const double start = system.conservedEnergy;
  EXPECT_DOUBLE_EQ(system.referenceEnergy, start);
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 0.0);
  EXPECT_TRUE(system.polymerRampWasActive);

  // a step inside the ramp: the whole change is ramp work, the drift stays zero
  system.runningEnergies.bond += 300.0;
  system.accountConservedEnergy();
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 300.0);
  EXPECT_DOUBLE_EQ(system.conservedEnergy - system.referenceEnergy, 0.0);
  EXPECT_DOUBLE_EQ(system.accumulatedDrift, 0.0);

  // the step that ends the ramp (lambda reaches one in its force evaluation) still counts as ramp work
  table.currentStep = 150;
  ASSERT_FALSE(table.rampsActive());
  system.runningEnergies.bond += 50.0;
  system.accountConservedEnergy();
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 350.0);
  EXPECT_DOUBLE_EQ(system.conservedEnergy - system.referenceEnergy, 0.0);
  EXPECT_FALSE(system.polymerRampWasActive);

  // steps without a ramp: the change is integration drift
  table.currentStep = 151;
  system.runningEnergies.bond += 2.0;
  system.accountConservedEnergy();
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 350.0);
  EXPECT_DOUBLE_EQ(system.conservedEnergy - system.referenceEnergy, 2.0);
  EXPECT_DOUBLE_EQ(system.accumulatedDrift, std::abs(2.0 / system.referenceEnergy));
  const double driftSoFar = system.accumulatedDrift;

  // a reaction: the jump of the potential of the new topology is ramp work; the drift carries over
  system.runningEnergies.bond += 1.0e4;
  system.accountTopologyChange();
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 350.0 + 1.0e4);
  EXPECT_DOUBLE_EQ(system.polymerReactionJumps, 1.0e4);
  EXPECT_DOUBLE_EQ(system.conservedEnergy - system.referenceEnergy, 2.0);
  EXPECT_DOUBLE_EQ(system.accumulatedDrift, driftSoFar);
  EXPECT_TRUE(system.polymerRampWasActive);
  EXPECT_DOUBLE_EQ(system.conservedEnergy, start + 350.0 + 2.0 + 1.0e4);

  // the first step after the reaction (the table has no new ramp here, the flag covers it)
  system.runningEnergies.bond -= 100.0;
  system.accountConservedEnergy();
  EXPECT_DOUBLE_EQ(system.polymerRampWork, 250.0 + 1.0e4);
  EXPECT_DOUBLE_EQ(system.conservedEnergy - system.referenceEnergy, 2.0);
  EXPECT_FALSE(system.polymerRampWasActive);

  // a system without polymer links: every change is drift
  System plain = makeRingOpeningSystem(5, 2, 0, 100, 100);
  plain.runningEnergies = RunningEnergy{};
  plain.runningEnergies.moleculeMoleculeVDW = -5.0e4;
  plain.resetConservedEnergyBookkeeping();
  plain.runningEnergies.bond += 300.0;
  plain.accountConservedEnergy();
  EXPECT_DOUBLE_EQ(plain.polymerRampWork, 0.0);
  EXPECT_DOUBLE_EQ(plain.conservedEnergy - plain.referenceEnergy, 300.0);
}

TEST_P(SpatialDecompositionDevice, engine_device_polymer_overlay_matches_host_with_broken_bonds)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  {
    System system = makeRingOpeningSystem(7, 24, 8, 1000, 100);
    ASSERT_EQ(system.polymerLinks.numberOfBrokenBonds(), 8uz);
    EXPECT_FALSE(system.polymerLinks.rampsActive());
    expectPolymerOverlayMatchesHost(pairDevice, system, "broken bonds, complete ramps");
  }
  {
    System system = makeRingOpeningSystem(11, 24, 8, 60, 100);
    EXPECT_TRUE(system.polymerLinks.rampsActive());
    expectPolymerOverlayMatchesHost(pairDevice, system, "broken bonds, active ramps");
  }
  {
    // second additions: two bonds at one nitrogen, chains of pair corrections
    System system = makeRingOpeningSystem(13, 24, 8, 60, 100, 1.5, 40.0, 4);
    ASSERT_EQ(system.polymerLinks.numberOfBonds(), 12uz);
    EXPECT_TRUE(system.polymerLinks.rampsActive());
    expectPolymerOverlayMatchesHost(pairDevice, system, "second additions, active ramps");
  }
}

namespace
{
void checkResidentPolymerSamples(SpatialDecompositionForceEngine& engine, System& s)
{
  engine.computeGradients(s);
  ASSERT_TRUE(engine.canSampleComponentEnergy());
  EXPECT_TRUE(engine.componentEnergyReady());
  for (auto step : {60uz, 1000uz})
  {
    SCOPED_TRACE(step);
    s.polymerLinks.currentStep = step;
    auto energy = engine.residentVelocityVerlet(s);
    energy += Interactions::computeInterMolecularTailEnergy(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms());
    ASSERT_TRUE(engine.componentEnergyReady());
    auto sampled = engine.sampleComponentEnergy(s, energy);
    engine.downloadResidentState(s);
    auto exact = s.computeMolecularPressure().first;
    if (s.polymerLinks.empty()) EXPECT_EQ(sampled.crossLinkEnergy.energy, 0.0);
    // Sampling and integration reduce pairs independently. Even a large discrepancy in the bulk
    // energy must leave the measured link contribution unchanged.
    auto perturbed = energy;
    perturbed.moleculeMoleculeCharge += 1024.0;
    auto repeat = engine.sampleComponentEnergy(s, perturbed);
    EXPECT_EQ(repeat.crossLinkEnergy.energy, sampled.crossLinkEnergy.energy);
    constexpr double epsilon = static_cast<double>(std::numeric_limits<float>::epsilon());
    EXPECT_NEAR(sampled.totalEnergy.energy, energy.potentialEnergy(),
                epsilon * std::max(1.0, std::abs(energy.potentialEnergy())));
    checkComponentEnergies(sampled, exact, s.components.size(), false);
  }
}
}  // namespace

TEST(spatial_decomposition, reaction_candidates_match_sorted_all_pairs)
{
  auto model = makePolymerSystem(7, 0, 0, 0, 0, 0.0);
  auto monomer = model.components.front();
  monomer.reactiveGroups.push_back(
      ReactiveGroup{.type = "vinyl", .atoms = {{"head", 2}, {"tail", 3}, {"side", 4}}, .initialState = "monomer"});
  System s(model.forceField, SimulationBox(44.0, 42.0, 43.0), false, 300.0, 1e5, 1.0, {}, {monomer}, {}, {128}, 5);
  auto& table = s.polymerLinks;
  table.scheme = model.polymerLinks.scheme;
  table.activate(s.components, s.numberOfMoleculesPerComponent);
  auto& rules = table.scheme.rules;
  // Propagation has unlike states. Test both a symmetric tail-tail rule and a symmetric tail-head rule.
  rules.push_back(rules[2]);
  rules.back().captureAtoms[1].role = rules[1].captureAtoms[1].role;
  rules.back().allowIntramolecular = true;
  rules.back().captureRadius = 5.0;
  rules[2].allowIntramolecular = false;
  rules[2].captureRadius = 3.3;
  RandomNumber random(783);
  const auto atoms = s.spanOfMoleculeAtoms();
  for (const auto& box : {SimulationBox(44.0, 42.0, 43.0), SimulationBox(38.0, 13.0, 42.0, 1.3, 1.5, 1.2),
                         SimulationBox(16.5, 23.0, 25.0)})
  {
    s.simulationBox = box;
    randomizeConfiguration(s, random);
    // Two groups across the periodic boundary and one exactly at the strict radius.
    atoms[1].position = {0.0, 0.0, 0.0};
    atoms[6].position = box.cell * double3(0.99, 0.0, 0.0);
    atoms[11].position = {rules[2].captureRadius, 0.0, 0.0};
    // At width 16.5 these sites are just inside the cutoff but map to cells 1 and 3 on a five-cell grid.
    atoms[16].position = {6.6, 0.0, 0.0};
    atoms[21].position = {std::nextafter(9.9, 0.0), 0.0, 0.0};
    // Exercise both orientations of the indexed propagation search, and the direct fallback.
    for (auto radicals : {128uz, 224uz, 32uz, 3uz})
    {
      SCOPED_TRACE(radicals);
      for (std::size_t i = 0; i < table.numberOfGroups(); ++i)
        table.groupState[i] = rules[1].reactantState[i < radicals ? 0 : 1];
      std::vector<Polymerization::Candidate> expected;
      for (std::uint16_t r = 1; r < rules.size(); ++r)
      {
        const auto& rule = rules[r];
        for (std::size_t a = 0; a < table.numberOfGroups(); ++a)
          for (std::size_t b = 0; b < table.numberOfGroups(); ++b)
          {
            if (a == b || (r == 2 && b < a)) continue;
            if (table.state(a) != rule.reactantState[0] || table.state(b) != rule.reactantState[1]) continue;
            if (!rule.allowIntramolecular && a / 2 == b / 2) continue;
            const auto i = table.atomOf(a, rule.captureAtoms[0].role, s.components);
            const auto j = table.atomOf(b, rule.captureAtoms[1].role, s.components);
            const auto dr = box.applyPeriodicBoundaryConditions(atoms[i].position - atoms[j].position);
            const double rr = double3::dot(dr, dr);
            if (rr < rule.captureRadius * rule.captureRadius)
              expected.push_back({std::sqrt(rr), r, a, b, i, j});
          }
      }
      std::ranges::sort(expected, {}, [](const auto& c) { return std::tuple(c.distance, c.rule, c.a, c.b); });
      ASSERT_FALSE(expected.empty());
      const auto actual = Polymerization::reactionCandidates(s, 1.0, 0);
      ASSERT_EQ(actual.size(), expected.size());
      if (radicals >= 32)
        EXPECT_TRUE(std::ranges::any_of(actual, [](const auto& pair)
                                       { return pair.rule == 2 && pair.atomA == 16 && pair.atomB == 21; }));
      for (std::size_t i = 0; i < actual.size(); ++i)
      {
        const auto& x = actual[i];
        const auto& y = expected[i];
        ASSERT_EQ(std::tie(x.rule, x.a, x.b, x.atomA, x.atomB), std::tie(y.rule, y.a, y.b, y.atomA, y.atomB)) << i;
        EXPECT_NEAR(x.distance, y.distance, 1.e-12);
      }
    }
  }
  s.simulationBox = SimulationBox{};
  EXPECT_THROW((void)Polymerization::reactionCandidates(s, 1.0, 0), std::runtime_error);
}

TEST(spatial_decomposition, parallel_host_mixture_matches_serial_across_charge_slabs)
{
  auto ff = makeWaterForceField();
  auto water = makeWater(ff);
  auto other = water;
  other.name = "second";
  System s(ff, SimulationBox(47.0, 48.0, 49.0, 1.35, 1.48, 1.59), false, 300.0, 1.e5, 1.0, {},
           {water, other}, {}, {350, 162}, 5);
  RandomNumber random(104);
  randomizeConfiguration(s, random);
  EnergyStatus serial, parallel;
  for (auto threads : {1uz, 3uz})
  {
    SpatialDecompositionForceEngine engine(settingsFor(threads, 1.0, 1.0));
    auto energy = engine.computeGradients(s) + s.computeTailCorrectionEnergies();
    auto& sample = threads == 1 ? serial : parallel;
    engine.sampleBulkEnergy(s, energy, sample);
    EXPECT_NEAR(sample.totalEnergy.energy, energy.potentialEnergy(), 1.e-8 * std::max(1.0, std::abs(energy.potentialEnergy())));
  }
  checkComponentEnergies(parallel, serial, 2, false);
  EXPECT_NEAR(parallel.totalEnergy.energy, serial.totalEnergy.energy, 1.e-10 * std::abs(serial.totalEnergy.energy));
}

TEST(spatial_decomposition, host_polymer_samples_follow_ramps_and_preserve_forces)
{
  for (auto first : {64uz, 30uz, 0uz, 18uz, 19uz})
  {
    SCOPED_TRACE(first);
    auto s = first ? makePolymerSystem(7, 20, 6, 60, 100, 2000.0, 3.2, true, first)
                   : makeRingOpeningSystem(7, 24, 8, 60, 100, 3.2, 40.0, 4);
    if (first == 18 || first == 19)
    {
      s.components[0].bondDipoles = {{0, 1, 0.02}};
      s.components[1].bondDipoles = {{1, 2, -0.03}};
      s.forceField.computePolarization = first == 19;
      s.forceField.omitInterPolarization = false;
      for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.6;
    }
    auto settings = settingsFor(2, 1.0, 0.45);
    settings.interpolationOrder = 6;
    SpatialDecompositionForceEngine engine(settings);
    EnergyStatus sampled;
    for (auto step : {60uz, 1000uz})
    {
      SCOPED_TRACE(step);
      s.polymerLinks.currentStep = step;
      auto energy = engine.computeGradients(s) + s.computeTailCorrectionEnergies();
      const auto gradients = gradientsOf(s);
      engine.sampleBulkEnergy(s, energy, sampled);
      EXPECT_EQ(gradients, gradientsOf(s));
      if (s.forceField.computePolarization) checkDirectPolarization(s, sampled);
      EXPECT_NEAR(sampled.totalEnergy.energy, energy.potentialEnergy(), 1.e-8 * std::max(1.0, std::abs(energy.potentialEnergy())));
      auto exact = s.computeMolecularPressure().first;
      checkComponentEnergies(sampled, exact, s.components.size(), false);
    }
  }
}

TEST(spatial_decomposition, direct_force_validation_defaults_to_small_systems)
{
  SpatialDecompositionSettings settings;
  EXPECT_TRUE(settings.checkForces(4096));
  EXPECT_FALSE(settings.checkForces(43000));
  settings.validateForceEngine = true;
  EXPECT_TRUE(settings.checkForces(172000));
  settings.validateForceEngine = false;
  EXPECT_FALSE(settings.checkForces(32));
}

TEST_P(SpatialDecompositionDevice, polymer_reaction_on_a_sample_step_uses_the_updated_host_state)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto s = makePolymerSystem(7, 20, 6, 60, 100, 2000.0, 3.2, true, 30);
  s.components.front().bondDipoles = {{0, 1, 0.02}};
  s.timeStep = 0.00001;
  auto settings = settingsFor(2, 1.0, 0.45);
  settings.interpolationOrder = 6;
  settings.pairDevice = GetParam();
  SpatialDecompositionForceEngine engine(settings);
  engine.computeGradients(s);
  engine.residentVelocityVerlet(s);
  ASSERT_TRUE(engine.componentEnergyReady());
  engine.downloadResidentState(s);
  s.polymerLinks.currentStep = 1000;
  engine.topologyChanged(s);
  EXPECT_FALSE(engine.componentEnergyReady());
  auto energy = engine.computeGradients(s) + s.computeTailCorrectionEnergies();
  ASSERT_TRUE(engine.componentEnergyReady());
  auto sampled = engine.sampleComponentEnergy(s, energy);
  auto exact = s.computeMolecularPressure().first;
  checkComponentEnergies(sampled, exact, s.components.size(), false);
  engine.residentVelocityVerlet(s);
  EXPECT_TRUE(engine.componentEnergyReady());
}

TEST_P(SpatialDecompositionDevice, resident_polymer_sample_without_charge_mesh)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto s = makePolymerSystem(7, 20, 6, 60, 100, 2000.0, 3.2, false, 30);
  s.forceField.useCharge = false;
  s.timeStep = 0.00001;
  auto settings = settingsFor(2);
  settings.pairDevice = GetParam();
  SpatialDecompositionForceEngine engine(settings);
  checkResidentPolymerSamples(engine, s);
}

TEST_P(SpatialDecompositionDevice, resident_polymer_sample_matches_direct_link_corrections)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  for (bool opening : {false, true})
  {
    SCOPED_TRACE(opening);
    auto s = opening ? makeRingOpeningSystem(7, 24, 8, 60, 100, 3.2, 40.0, 4)
                     : makePolymerSystem(7, 20, 6, 60, 100, 2000.0, 3.2, true);
    s.components.front().bondDipoles = {{0, 1, 0.02}};
    s.timeStep = 0.00001;
    auto settings = settingsFor(2, 1.0, 0.45);
    settings.interpolationOrder = 6;
    settings.pairDevice = GetParam();
    settings.deviceMesh = settings.deviceBonded = settings.resident = true;
    SpatialDecompositionForceEngine engine(settings);
    checkResidentPolymerSamples(engine, s);
    ASSERT_FALSE(s.polymerLinks.unlisted.empty());
  }
}

TEST_P(SpatialDecompositionDevice, resident_polymer_retypes_follow_component_boundaries)
{
  if (!DeviceStep::available(GetParam())) GTEST_SKIP() << "no " << pairDeviceName(GetParam()) << " device";
  auto settings = settingsFor(2, 1.0, 0.45);
  settings.interpolationOrder = 6;
  settings.pairDevice = GetParam();
  settings.deviceMesh = settings.deviceBonded = settings.resident = true;
  SpatialDecompositionForceEngine engine(settings);

  // Change the reactions at fixed composition, then move the boundary
  // between species without changing either the atom count or the links.
  std::size_t baseBytes = 0;
  for (auto [first, dimers] : {std::pair{30uz, 0uz}, std::pair{30uz, 20uz}, std::pair{18uz, 20uz}})
  {
    SCOPED_TRACE(::testing::Message() << "first " << first << " dimers " << dimers);
    auto s = makePolymerSystem(7, dimers, dimers ? 6uz : 0uz, 60, 100, 2000.0, 3.2, true, first);
    s.components.front().bondDipoles = {{0, 1, 0.02}};
    s.timeStep = 1.e-5;
    if (engine.initialized() && first == 30) engine.topologyChanged(s);
    checkResidentPolymerSamples(engine, s);
    if (first == 30)
    {
      PolymerOverlayTopology topology;
      topology.build(s, s.polymerLinks);
      if (dimers) ASSERT_GT(topology.numberOfRetypeCorrections, 0uz);
      const auto timings = engine.writeTimings();
      constexpr std::string_view marker = "real-space readback ";
      const auto start = timings.find(marker);
      ASSERT_NE(start, std::string::npos);
      const auto bytes = std::stoull(timings.substr(start + marker.size()));
      if (!dimers) baseBytes = bytes;
      EXPECT_EQ(bytes, baseBytes + topology.numberOfRetypeCorrections * sizeof(float));
      EXPECT_TRUE(engine.writeStatus().contains(std::format("{} bytes read back for real space", bytes)));
    }
  }
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_polymer_overlay_nve)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  // the overlay on the device in both runs (host integration with device forces against the resident integrator);
  // a mid-ramp state that stays constant (the driver advances the step). Mid-ramp the pairs across the new bonds
  // still carry (1 - lambda) of their full-strength repulsion, so the bonds start near the capture distance of the
  // driver rather than at the bond length (where that repulsion is ~1e7 K per pair, not integrable)
  const auto makeSystem = [](std::size_t seed) { return makePolymerSystem(seed, 20, 6, 60, 100, 2000.0, 3.2); };
  expectResidentMatchesHost(makeSystem, pairDevice, false, 60, 0.0005, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_polymer_overlay_nvt)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  const auto makeSystem = [](std::size_t seed) { return makePolymerSystem(seed, 20, 6, 1000, 100, 2000.0); };
  expectResidentMatchesHost(makeSystem, pairDevice, true, 40, 0.0005, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

// The resident integrator with broken bonds and second additions (chains of pair corrections and overrides), with
// the ramps active: the removed ring terms, the released pairs and the retyped terms on the device.
TEST_P(SpatialDecompositionDevice, resident_integrator_matches_host_polymer_overlay_with_broken_bonds)
{
  const PairDevice pairDevice = GetParam();
  if (!DeviceStep::available(pairDevice)) GTEST_SKIP() << "no " << pairDeviceName(pairDevice) << " device";
  const auto makeSystem = [](std::size_t seed) { return makeRingOpeningSystem(seed, 24, 8, 60, 100, 3.2, 40.0, 4); };
  {
    System system = makeSystem(7);
    ASSERT_EQ(system.polymerLinks.numberOfBrokenBonds(), 12uz);
    EXPECT_TRUE(system.polymerLinks.rampsActive());
  }
  expectResidentMatchesHost(makeSystem, pairDevice, true, 40, 0.0005, 0.3,
                            {.position = 1e-4, .velocity = 1e-4, .energy = 1e-4, .drift = 1e-5});
}

TEST(spatial_decomposition, md_driver_resume_of_a_finished_or_empty_stage_does_not_loop)
{
  // goto continue*Stage at the end of `for (; currentCycle < N; ++currentCycle)` increments once and must then
  // exit: with `!=`, a checkpoint at currentCycle == N (or N == 0) wraps around 2^64 times
  MolecularDynamicsSpatialDecomposition md;
  md.outputToFiles = false;
  md.printEvery = 1;
  md.writeBinaryRestartEvery = 1;
  md.optimizeMCMovesEvery = 1;

  md.numberOfPreInitializationCycles = 0;
  md.simulationStage = MolecularDynamicsSpatialDecomposition::SimulationStage::PreInitialization;
  md.currentCycle = 0;
  md.preInitialize();

  md.numberOfInitializationCycles = 3;
  md.simulationStage = MolecularDynamicsSpatialDecomposition::SimulationStage::Initialization;
  md.currentCycle = 3;
  md.initialize();

  md.numberOfEquilibrationCycles = 5;
  md.simulationStage = MolecularDynamicsSpatialDecomposition::SimulationStage::Equilibration;
  md.currentCycle = 5;
  md.equilibrate();

  md.numberOfProductionCycles = 7;
  md.simulationStage = MolecularDynamicsSpatialDecomposition::SimulationStage::Production;
  md.currentCycle = 7;
  md.production();

  md.numberOfProductionCycles = 0;
  md.simulationStage = MolecularDynamicsSpatialDecomposition::SimulationStage::Production;
  md.currentCycle = 0;
  md.production();
}

// The hybrid MC trajectory feels the polymer links: with a small time step the Hamiltonian that decides the acceptance,
// which includes the link energy, is conserved, and nearly every trial is accepted. Without the link forces the atoms
// fly apart along the stiff link potential at constant kinetic energy.
TEST(spatial_decomposition, hybrid_mc_trajectory_follows_the_polymer_links)
{
  System system = makePolymerSystem(7, 20, 6, 1000, 100, 2000.0);
  ASSERT_GT(system.polymerLinks.numberOfBonds(), 0uz);
  ASSERT_FALSE(system.polymerLinks.rampsActive());

  RandomNumber random(53);
  system.hybridMCUseForceEngine = false;
  system.numberOfHybridMCSteps = 20;
  system.mc_moves_statistics.setMaxChange(Move::Types::HybridMC, 0.0002);
  system.runningEnergies = system.computeTotalEnergies();

  std::size_t accepted{0};
  const std::size_t trials{30};
  for (std::size_t trial = 0; trial < trials; ++trial)
  {
    const std::optional<RunningEnergy> energy = MC_Moves::hybridMCMove(random, system);
    if (energy)
    {
      system.runningEnergies = energy.value();
      ++accepted;
    }
  }
  EXPECT_GE(accepted, trials - 3);
}

// With a barostat the automatic cutoffs follow the cell every step, which the resident integrator does not do: the
// support test refuses them. An automatic Coulomb cutoff is one of them whether the Ewald parameters are automatic
// or not, and automatic Ewald parameters with a fixed Coulomb cutoff change nothing, since they are re-derived only
// when that cutoff is.
TEST(spatial_decomposition, resident_support_refuses_an_automatic_coulomb_cutoff_with_a_barostat)
{
  System system = makeWaterSystem(3);
  system.thermobarostat =
      Thermobarostat(MolecularDynamicsEnsemble::NPT, CellMinimizationType::Isotropic, MonoclinicAngleType::Beta, 300.0,
                     system.pressure, system.timeStep, system.translationalDegreesOfFreedom, 3, 1, 1.0);
  std::string reason;

  system.forceField.cutOffCoulombAutomatic = false;
  system.forceField.automaticEwald = false;
  EXPECT_TRUE(DeviceResident::supports(system, reason)) << reason;

  // an automatic Coulomb cutoff with manual Ewald parameters still follows the cell
  system.forceField.cutOffCoulombAutomatic = true;
  system.forceField.automaticEwald = false;
  EXPECT_FALSE(DeviceResident::supports(system, reason));
  EXPECT_NE(reason.find("automatic cutoffs"), std::string::npos) << reason;

  // automatic Ewald parameters with a fixed Coulomb cutoff never change
  system.forceField.cutOffCoulombAutomatic = false;
  system.forceField.automaticEwald = true;
  EXPECT_TRUE(DeviceResident::supports(system, reason)) << reason;

  // an empty system: the integrator buffers would be zero-sized
  ForceField waterForceField = makeWaterForceField();
  System empty(waterForceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {},
               {makeWater(waterForceField)}, {}, {0}, 5);
  EXPECT_FALSE(DeviceResident::supports(empty, reason));
  EXPECT_EQ(reason, "no molecules to integrate");
}

TEST(spatial_decomposition, simultaneous_breaks_release_pairs_across_both_bonds)
{
  RandomNumber random(419);
  auto system = makeChainSystem(false, random);
  auto& table = system.polymerLinks;
  table.brokenBonds = {{{0, 0, 0}, {0, 0, 1}, 0, 10}, {{0, 0, 1}, {0, 0, 2}, 0, 10}};
  table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent, system.spanOfMoleculeAtoms());
  for (const std::uint32_t end : {2u, 3u})
  {
    EXPECT_EQ(std::ranges::count_if(table.pairCorrections, [&](const auto& pair)
    {
      return pair.atoms[0] == 0 && pair.atoms[1] == end && pair.wanted == PolymerLinkTable::PairState::Full &&
             pair.step == 10;
    }), 1);
  }
}

TEST(spatial_decomposition, existing_links_ramp_on_retyping_and_adjacent_breaks)
{
  auto system = makeRingOpeningSystem(5, 2, 1, 150, 100);
  auto& table = system.polymerLinks;
  auto atoms = system.spanOfMoleculeAtoms();
  const auto original = table.linkBonds.at(0).potential;
  table.retypings.push_back({{0, 1, 4}, atoms[9].type, 0, 120});
  atoms[9].type = 0;
  table.brokenBonds.push_back({{0, 1, 3}, {0, 1, 4}, 0, 140});
  table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent, atoms);
  ASSERT_EQ(table.linkBonds.size(), 2uz);
  EXPECT_EQ(table.linkBonds[0].potential.parameters, original.parameters);
  EXPECT_EQ(table.linkBonds[0].endStep, 120uz);
  EXPECT_EQ(table.linkBonds[1].startStep, 120uz);
  EXPECT_FALSE(table.linkBonds[1].endStep);
  EXPECT_TRUE(std::ranges::any_of(table.linkBends, [](const auto& bend)
  {
    return bend.startStep == 120 && bend.endStep == 140 && std::ranges::contains(bend.atoms, 8u);
  }));
}

TEST(spatial_decomposition, empty_device_grid_accepts_zero_and_sparse_cutoffs)
{
  CellList cells;
  DeviceStep step;
  const SimulationBox box(50000.0, 50000.0, 50000.0);
  for (const double cutoff : {0.0, 1.0})
  {
    cells.listCutoff = cutoff;
    step.beginBuild(cells, box, 1);
    EXPECT_EQ(step.numberOfSlots(), 0uz);
  }
}

TEST(spatial_decomposition, barostat_window_uses_the_selected_pressure_units)
{
  MolecularDynamicsSpatialDecomposition md;
  auto& system = md.systems.emplace_back();
  system.thermobarostat.emplace();
  system.thermobarostat->pressure = 1.25;

  struct RestoreUnits
  {
    Units::System saved{Units::unitSystem};
    ~RestoreUnits() { Units::setUnits(saved); }
  } restore;
  for (const auto mode : {Units::System::ReducedUnits, Units::System::RASPA})
  {
    Units::setUnits(mode);
    const bool reduced = mode == Units::System::ReducedUnits;
    const double factor = reduced ? 1.0 : 1.e-5 * Units::PressureConversionFactor;
    const std::string unit = reduced ? Units::unitOfPressureString : "bar";
    double3x3 sum{};
    sum.ax = 4.0;
    sum.by = 6.0;
    sum.cz = 8.0;
    md.barostatPressureWindowSum = {sum};
    md.barostatPressureWindowCount = {2};
    const auto report = md.writeBarostatPressureWindow(0);
    EXPECT_NE(report.find(std::format("{: .4e} [{}]", 4.0 * factor, unit)), std::string::npos) << report;
    EXPECT_NE(report.find(std::format("Barostat pressure:   {: .6e} [{}]", 3.0 * factor, unit)), std::string::npos) << report;
    EXPECT_NE(report.find(std::format("external pressure {: .6e} [{}]", 1.25 * factor, unit)), std::string::npos);
    EXPECT_TRUE(md.writeBarostatPressureWindow(0).empty());
  }
}

// The plans of a mesh are made under a lock, FFTW's planner being one table for the whole process, and were
// destroyed without it: a replica that resets its mesh while another one plans. Several threads make and discard
// meshes here, each solving on its own in between, and every one of them has to give the energy of a mesh that
// was made alone.
TEST(spatial_decomposition, meshes_made_and_discarded_by_several_threads_at_once)
{
  const SimulationBox box(16.0, 16.0, 16.0);
  const std::array<std::uint32_t, 1> indices{0};
  const double coordinate = 8.0, unit = 1.0;
  const auto energyOf = [&](PPPM& mesh)
  {
    mesh.spread(0, indices, &coordinate, &coordinate, &coordinate, &unit, &unit);
    return mesh.solve(true);
  };
  PPPM alone;
  alone.initializeMesh(box, 0.36, int3(12, 12, 12), 3, 1, 1.0, false);
  const double reference = energyOf(alone);

  constexpr std::size_t numberOfThreads = 8;
  constexpr std::size_t numberOfRounds = 40;
  std::vector<double> largestDifference(numberOfThreads, 0.0);
  {
    std::vector<std::jthread> threads;
    for (std::size_t t = 0; t < numberOfThreads; ++t)
    {
      threads.emplace_back([&, t]
      {
        for (std::size_t round = 0; round < numberOfRounds; ++round)
        {
          PPPM mesh;
          mesh.initializeMesh(box, 0.36, int3(12, 12, 12), 3, 1, 1.0, false);
          largestDifference[t] = std::max(largestDifference[t], std::abs(energyOf(mesh) - reference));
          // (made again over the plans it holds, and moved from: both release them)
          mesh.initializeMesh(box, 0.36, int3(10, 10, 10), 3, 1, 1.0, false);
          PPPM taken = std::move(mesh);
        }
      });
    }
  }
  for (const double difference : largestDifference) EXPECT_LT(difference, 1.0e-12);
}
