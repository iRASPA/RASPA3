#include <gtest/gtest.h>

#define CL_TARGET_OPENCL_VERSION 120
#define CL_SILENCE_DEPRECATION
#ifdef __APPLE__
#include <OpenCL/cl.h>
#elif _WIN32
#include <CL/cl.h>
#else
#include <CL/opencl.h>
#endif

import std;

import int3;
import uint3;
import double3;
import double3x3;
import unit_cell;
import randomnumbers;
import opencl;
import crystal;
import pair_interactions;
import sampled_structure;
import sampling_backend;
import mc_backend;
import mc_opencl_backend;
import mc_surface_area;
import mc_opencl_surface_area;
import integration_surface_area;
import integration_opencl_surface_area;
import mc_pore_size_distribution;
import mc_opencl_pore_size_distribution;
import voronoi_network;
import pore_diameters;
import energy_shared_linear_probe;
import energy_shared_bet_surface_area;
import energy_shared_nldft;
import energy_shared_well_field;
import energy_shared_well_surface;
import energy_shared_energy_backend;
import energy_shared_molecular_energy_grid;
import energy_shared_electrostatic_potential_grid;
import energy_backend;

// The bulk fluid of the density functional when it is cold, the midplane of a slit and the trim level of a field
// without a well, the store of the molecular field, spheres that stand on one centre in the sampled surface areas,
// the edges of the sampled routes on the device, and the union-find of the widest percolating path.

namespace
{

// ---------------------------------------------------------------------------------------------------------------
// The uniform fluid of the functional, written out once more: Carnahan-Starling hard spheres of one site and the
// attraction in mean field, in Kelvin and molecules per Å³.

constexpr double kelvinPerCubicAngstromInPascal = 1.380649e7;

struct UniformFluid
{
  double temperature;
  double packingPerDensity;  // π d³ / 6
  double attraction;         // a, K Å³

  double packing(double density) const { return packingPerDensity * density; }

  double chemicalPotential(double density) const
  {
    const double e = packing(density);
    const double o = 1.0 - e;
    return temperature * std::log(density) + temperature * e * (8.0 - 9.0 * e + 3.0 * e * e) / (o * o * o) +
           attraction * density;
  }
};

UniformFluid uniformFluidOf(const NLDFTOptions &options, const NLDFTBulk &bulk)
{
  const double d = options.hardSphereDiameter;
  return UniformFluid{options.temperature, std::numbers::pi * d * d * d / 6.0, bulk.meanFieldIntegral};
}

// A Lennard-Jones fluid of sigma = d = 3.5 Å, cut at five sigma, at a temperature of one Kelvin: its well depth in
// Kelvin is its well depth in kT.
NLDFTOptions coldFluid(double wellDepthInKT)
{
  NLDFTOptions options;
  options.temperature = 1.0;
  options.sigma = 3.5;
  options.hardSphereDiameter = 3.5;
  options.cutoff = 5.0 * 3.5;
  options.epsilon = wellDepthInKT;
  return options;
}

// Two phases are in equilibrium at one chemical potential. Each is a sum of terms as large as a rho of the liquid,
// rounded in its sixteenth digit; some ten thousand such roundings are allowed.
void expectOneChemicalPotential(const NLDFTOptions &options, const NLDFTBulk &bulk, const std::string &what)
{
  const UniformFluid fluid = uniformFluidOf(options, bulk);
  ASSERT_GT(bulk.gasDensity, 0.0) << what;
  ASSERT_GT(bulk.liquidDensity, bulk.gasDensity) << what;
  ASSERT_LT(fluid.packing(bulk.liquidDensity), 1.0) << what;
  const double scale = std::abs(fluid.attraction) * bulk.liquidDensity;
  EXPECT_NEAR(fluid.chemicalPotential(bulk.gasDensity), fluid.chemicalPotential(bulk.liquidDensity), 1.0e-12 * scale)
      << what;
}

}  // namespace


// A fluid with a well of seven kT coexists at a chemical potential of -63.006 kT, with a gas of 4.33e-28 molecules
// per Å³ and a liquid packed to 0.7075 (the same Maxwell construction worked out apart from the code). The search
// for the density of the gas began at 1e-18, and that is what came back: a gas 2.3e9 times too dense, at a chemical
// potential of -41.4 kT against the liquid's -63, and a saturation pressure too high by the same factor.
TEST(nldft_well_and_sampling_fixes, the_gas_of_a_cold_fluid_is_as_dilute_as_its_chemical_potential_says)
{
  const NLDFTOptions options = coldFluid(7.0);
  const NLDFTBulk bulk = nldftBulkCoexistence(options);
  const UniformFluid fluid = uniformFluidOf(options, bulk);

  EXPECT_NEAR(bulk.gasDensity / 4.3346776584986e-28, 1.0, 1.0e-9);
  EXPECT_NEAR(fluid.packing(bulk.liquidDensity), 0.70748909349347, 1.0e-9);
  EXPECT_NEAR(fluid.chemicalPotential(bulk.liquidDensity), -63.005735354267, 1.0e-9);
  expectOneChemicalPotential(options, bulk, "a well of 7 kT");

  // So dilute a gas is ideal: its second virial term is some 1e-24 of the first.
  EXPECT_NEAR(bulk.saturationPressure / (kelvinPerCubicAngstromInPascal * options.temperature * bulk.gasDensity), 1.0,
              1.0e-12);
  EXPECT_FALSE(bulk.experimentalSaturation);
}

// The same for fluids just past where the gas goes below 1e-18 (a well of 4.92 kT, whose gas was 1.14 times too
// dense, and of 5 kT, 2.5 times), and for the nitrogen of the functional at 15 K, whose saturation pressure was
// 1.5e6 times too high.
TEST(nldft_well_and_sampling_fixes, gas_and_liquid_of_a_cold_fluid_are_at_one_chemical_potential)
{
  for (const double wellDepth : {4.92, 5.0, 7.0})
  {
    const NLDFTOptions options = coldFluid(wellDepth);
    expectOneChemicalPotential(options, nldftBulkCoexistence(options), std::format("a well of {} kT", wellDepth));
  }

  NLDFTOptions nitrogen;
  nitrogen.temperature = 15.0;
  const NLDFTBulk bulk = nldftBulkCoexistence(nitrogen);
  expectOneChemicalPotential(nitrogen, bulk, "nitrogen at 15 K");
  EXPECT_NEAR(bulk.gasDensity / 6.543111887006e-25, 1.0, 1.0e-9);
  EXPECT_NEAR(bulk.saturationPressure / (kelvinPerCubicAngstromInPascal * 15.0 * bulk.gasDensity), 1.0, 1.0e-12);

  // The reservoir of an isotherm at this saturation pressure: the gas at x = 1 is the gas of the coexistence, and
  // at half the pressure it is half as dense.
  EXPECT_NEAR(nldftGasDensity(nitrogen, bulk, 1.0) / bulk.gasDensity, 1.0, 1.0e-9);
  EXPECT_NEAR(nldftGasDensity(nitrogen, bulk, 0.5) / bulk.gasDensity, 0.5, 1.0e-9);
}

// With a well of nine kT the liquid spinodal is at a packing fraction of 0.6007, and of thirteen at 0.637. The
// spinodals were scanned for up to 0.60 only: the second was not found, and the fluid was said to have no
// coexistence. The gas densities are those of the same Maxwell construction worked out apart from the code.
TEST(nldft_well_and_sampling_fixes, a_fluid_whose_liquid_spinodal_is_packed_above_0_60_has_a_coexistence)
{
  struct Case
  {
    double wellDepth;
    double gasDensity;
    double liquidPacking;
  };
  for (const Case &entry : {Case{9.0, 1.8604878119559e-37, 0.73308578625692}, Case{13.0, 5.686104484698e-57, 0.76622302700832},
                            Case{40.0, 8.98109369274e-200, 0.84292129017608}})
  {
    const std::string what = std::format("a well of {} kT", entry.wellDepth);
    const NLDFTOptions options = coldFluid(entry.wellDepth);
    NLDFTBulk bulk;
    ASSERT_NO_THROW(bulk = nldftBulkCoexistence(options)) << what;
    const UniformFluid fluid = uniformFluidOf(options, bulk);

    EXPECT_NEAR(bulk.gasDensity / entry.gasDensity, 1.0, 1.0e-9) << what;
    EXPECT_NEAR(fluid.packing(bulk.liquidDensity), entry.liquidPacking, 1.0e-9) << what;
    expectOneChemicalPotential(options, bulk, what);

    // (the gas spinodal bounds the reservoir of an isotherm)
    EXPECT_NEAR(nldftGasDensity(options, bulk, 1.0) / bulk.gasDensity, 1.0, 1.0e-9) << what;
  }
}

// Where there is no loop there is still none, close to the critical temperature of the functional's nitrogen
// (133.26 K) as far from it, and a gas more dilute than a double can say is said to be that.
TEST(nldft_well_and_sampling_fixes, a_fluid_has_a_coexistence_below_its_critical_temperature_and_none_above)
{
  NLDFTOptions options;
  for (const double temperature : {100.0, 130.0, 133.0})
  {
    options.temperature = temperature;
    NLDFTBulk bulk;
    ASSERT_NO_THROW(bulk = nldftBulkCoexistence(options)) << temperature;
    expectOneChemicalPotential(options, bulk, std::format("{} K", temperature));
  }
  for (const double temperature : {133.5, 140.0, 300.0})
  {
    options.temperature = temperature;
    EXPECT_THROW(nldftBulkCoexistence(options), std::domain_error) << temperature;
  }

  // a well of two hundred kT: a gas at exp(-2000)
  try
  {
    nldftBulkCoexistence(coldFluid(200.0));
    ADD_FAILURE() << "a saturation pressure below the smallest number was returned as one";
  }
  catch (const std::domain_error &error)
  {
    EXPECT_NE(std::string(error.what()).find("too low"), std::string::npos) << error.what();
  }
}

// The fluids the functional is used for are where they were: the nitrogen of Ravikovitch at 77.355 K and at 120 K,
// and the dumbbell with site attraction at 35 K. The numbers are those of the bisections between the bounds that
// were written in; between the new bounds a bisection ends on a neighbouring double of the same density (they
// differ by 4e-15 of the value at most here), and some ten thousand such steps are allowed.
TEST(nldft_well_and_sampling_fixes, the_coexistence_of_the_usual_fluids_has_not_moved)
{
  NLDFTOptions options;
  NLDFTBulk bulk = nldftBulkCoexistence(options);
  EXPECT_NEAR(bulk.saturationPressure / 102274.35442816137, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.gasDensity / 9.9108304842872557e-05, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.liquidDensity / 0.017367254814661184, 1.0, 1.0e-12);

  options.temperature = 120.0;
  bulk = nldftBulkCoexistence(options);
  EXPECT_NEAR(bulk.saturationPressure / 2110003.6054591145, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.gasDensity / 0.0019058035854710746, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.liquidDensity / 0.010355283472015017, 1.0, 1.0e-12);

  NLDFTOptions dumbbell;
  dumbbell.dumbbellSiteOffsets = {-0.55, 0.55};
  dumbbell.dumbbellSiteDiameter = 3.306;
  dumbbell.attractiveSiteOffsets = {-0.55, 0.55};
  dumbbell.attractiveSigma = 3.306;
  dumbbell.attractiveEpsilon = 36.0;
  dumbbell.hardSphereDiameter = 3.306;
  dumbbell.sigma = 3.306;
  dumbbell.cutoff = 5.0 * 3.306;
  dumbbell.nitrogenProbe = true;
  dumbbell.temperature = 35.0;
  bulk = nldftBulkCoexistence(dumbbell);
  EXPECT_NEAR(bulk.saturationPressure / 1855.6656663678464, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.gasDensity / 3.849850528839371e-06, 1.0, 1.0e-12);
  EXPECT_NEAR(bulk.liquidDensity / 0.01591415758991107, 1.0, 1.0e-12);
}


// ---------------------------------------------------------------------------------------------------------------
// The well surface.

namespace
{

PairInteractions oneType(double size, double strength)
{
  PairInteractions interactions;
  interactions.numberOfTypes = 1;
  interactions.names = {"X"};
  interactions.charges = {0.0};
  interactions.parameters = {PairParameters{size, strength, 0.0}};
  interactions.cutOffVDW = 20.0;
  interactions.cutOffCoulomb = 20.0;
  return interactions;
}

Crystal boxWithOneAtom(const UnitCell &cell)
{
  Crystal framework;
  framework.name = "nldft_well_and_sampling_fixes_box";
  framework.unitCell = cell;
  framework.mass = 1.0;
  framework.atoms.push_back(CrystalAtom{double3(0.5, 0.5, 0.5), 0.0, 0});
  framework.fractionalPositions.push_back(
      double3(0.5 / cell.lengthA, 0.5 / cell.lengthB, 0.5 / cell.lengthC));
  return framework;
}

// A field that is repulsive and outside every well, for wells to be written into.
WellField blankField(uint3 gridSize, const UnitCell &cell, const PairInteractions &interactions)
{
  WellField field;
  field.gridSize = gridSize;
  field.unitCell = cell;
  const std::size_t n = gridSize.x * gridSize.y * gridSize.z;
  field.energy.assign(n, 10.0f);
  field.distance.assign(n, 1.0f);
  field.reliability.assign(n, 1.0f);
  field.numberOfOrientations = 1;
  field.ceiling = 1.0e7;
  field.probe = LinearProbe::singleSite(interactions, "X").value();
  return field;
}

// A voxel of the merged well: below the level, inside the contact distance, with the walls cancelling.
void markFilament(WellField &field, std::size_t i)
{
  field.energy[i] = -100.0f;
  field.distance[i] = -0.5f;
  field.reliability[i] = 0.0f;
}

// A voxel of a rib across the well: in the channel as the well is, and above the level.
void markRib(WellField &field, std::size_t i)
{
  field.distance[i] = -0.5f;
  field.reliability[i] = 0.0f;
}

}  // namespace


// A slit across a, nine voxels thick, with a rib along c in every other row of b. A voxel of the slit is half a
// voxel from a rib wherever it stands, so the inscribed radius is level across the whole thickness and all nine
// voxels of a column along a are ridge. Each column is one face of the midplane, and there is a column for every
// row of b between two ribs: half the b-c face of the cell. Shared with the two neighbours along the column only,
// the nine voxels came to 2/2 + 7/3 faces, and the midplane to three and a third times its area.
TEST(nldft_well_and_sampling_fixes, a_ridge_that_is_several_voxels_thick_is_one_face_of_the_midplane)
{
  const double lx = 12.0, ly = 12.0, lz = 12.0;
  const uint3 gridSize{32, 32, 32};
  const PairInteractions interactions = oneType(3.0, 100.0);
  const Crystal framework = boxWithOneAtom(UnitCell(lx, ly, lz));

  WellField field = blankField(gridSize, framework.unitCell, interactions);
  for (std::size_t k = 0; k < gridSize.z; ++k)
  {
    for (std::size_t j = 0; j < gridSize.y; ++j)
    {
      for (std::size_t i = 12; i <= 20; ++i)
      {
        if (j % 2 == 0)
          markRib(field, field.voxelIndex(i, j, k));
        else
          markFilament(field, field.voxelIndex(i, j, k));
      }
    }
  }

  const WellSurface surface = wellSurfaceOfField(framework, interactions, field, 0.0, 0.001, 0.0, {});

  ASSERT_EQ(surface.filamentVoxels.size(), 9uz * 16uz * 32uz);
  // (the normal of the midplane is along a to the rounding of the gyration tensor of the ridge)
  EXPECT_NEAR(surface.filamentMedialArea, 0.5 * ly * lz, 1.0e-9 * ly * lz);
  double packed = 0.0;
  for (const FilamentVoxel &voxel : surface.filamentVoxels) packed += voxel.area;
  EXPECT_NEAR(packed, surface.filamentMedialArea, 1.0e-9 * ly * lz);
}

// A column of ridge voxels that goes all the way round the cell: a sheet in the plane of a and the diagonal of b
// and c, on a grid of four by three by three voxels of 4 Å, so coarse that no voxel has the six ridge voxels within
// 4 Å that give a plane its normal, which is then taken along a. Each column of four voxels along a is one face
// of 16 Å², and there are three. With each voxel sharing the face with its two neighbours the four of them came
// to four thirds of it; and a walk along the column that does not stop where it started does not stop.
TEST(nldft_well_and_sampling_fixes, a_ridge_column_right_round_the_cell_is_one_face)
{
  const uint3 gridSize{4, 3, 3};
  const PairInteractions interactions = oneType(3.0, 100.0);
  const Crystal framework = boxWithOneAtom(UnitCell(16.0, 12.0, 12.0));

  WellField field = blankField(gridSize, framework.unitCell, interactions);
  for (std::size_t j = 0; j < 3; ++j)
  {
    for (std::size_t i = 0; i < 4; ++i) markFilament(field, field.voxelIndex(i, j, j));
  }

  const WellSurface surface = wellSurfaceOfField(framework, interactions, field, 0.0, 0.001, 0.0, {});

  ASSERT_EQ(surface.filamentVoxels.size(), 12uz);
  EXPECT_NEAR(surface.filamentMedialArea, 3.0 * 16.0, 1.0e-9);
}

// A field that is repulsive everywhere has a least energy above nought. A quarter of it is not a level with a well
// left below it: it is a level further below the whole field than the one asked for (for a level between a quarter
// of the least energy and the least energy itself), and it was reported as the trim level that had been used.
TEST(nldft_well_and_sampling_fixes, the_trim_level_of_a_field_without_a_well_is_the_one_asked_for)
{
  const uint3 gridSize{8, 8, 8};
  const PairInteractions interactions = oneType(3.0, 100.0);
  const Crystal framework = boxWithOneAtom(UnitCell(12.0, 12.0, 12.0));

  const WellField repulsive = blankField(gridSize, framework.unitCell, interactions);
  ASSERT_DOUBLE_EQ(repulsive.deepestEnergy(), 10.0);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(repulsive, 0.0), 0.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(repulsive, 4.0), 4.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(repulsive, -3.0), -3.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(repulsive, 12.0), 12.0f);

  const WellSurface surface = wellSurfaceOfField(framework, interactions, repulsive, 0.0, 0.001, 0.0, {});
  EXPECT_DOUBLE_EQ(surface.isoValue, 0.0);
  EXPECT_DOUBLE_EQ(surface.area, 0.0);
  EXPECT_DOUBLE_EQ(surface.filamentVolume, 0.0);

  // With a well the level is what it was: the one asked for where the well reaches below it, and a quarter of
  // the well's depth where it does not.
  WellField withAWell = repulsive;
  markFilament(withAWell, withAWell.voxelIndex(4, 4, 4));
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(withAWell, 0.0), 0.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(withAWell, -40.0), -40.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(withAWell, -100.0), -25.0f);
  EXPECT_FLOAT_EQ(effectiveTrimIsovalue(withAWell, -300.0), -25.0f);
}


// ---------------------------------------------------------------------------------------------------------------
// The molecular field that is kept from one property to the next.

namespace
{

Crystal oneAtomOfType(std::size_t type)
{
  Crystal framework;
  framework.name = "nldft_well_and_sampling_fixes_atom";
  framework.unitCell = UnitCell(10.0, 10.0, 10.0);
  framework.mass = 16.0;
  framework.atoms.push_back(CrystalAtom{double3(5.0, 5.0, 5.0), 0.0, type});
  framework.fractionalPositions.push_back(double3(0.5, 0.5, 0.5));
  return framework;
}

struct ForgetTheFieldOnExit
{
  ~ForgetTheFieldOnExit() { forgetMolecularField(); }
};

}  // namespace


// The field of a Lennard-Jones pair is kept, and a table with the same three numbers for a pair of another form (a
// 9-6 pair, say, read as its zero crossing and well depth) asked for the same field: the form was no part of what
// the request was known by, the field of the 12-6 pair came back, and the builder that refuses such a pair was
// never asked.
TEST(nldft_well_and_sampling_fixes, a_pair_of_another_form_is_not_handed_the_field_kept_for_the_lennard_jones_pair)
{
  const ForgetTheFieldOnExit forget;
  forgetMolecularField();

  const EnergyBackend backend = cpuEnergyBackend();
  const PairInteractions lennardJones = oneType(3.0, 100.0);
  const Crystal framework = oneAtomOfType(0);
  const LinearProbe probe = LinearProbe::singleSite(lennardJones, "X").value();
  const uint3 gridSize{8, 8, 8};

  auto build = [&](const PairInteractions &interactions)
  { return buildMolecularField(backend, interactions, framework, probe, gridSize, 1, 300.0, false, 1.0e-6); };

  EXPECT_FALSE(build(lennardJones).reused);
  EXPECT_TRUE(build(lennardJones).reused);

  PairInteractions nineSix = lennardJones;
  nineSix.otherForms = {"9-6"};
  EXPECT_THROW(build(nineSix), std::runtime_error);

  // A list of forms that names none is the table without a list, and its field the same field.
  PairInteractions noneNamed = lennardJones;
  noneNamed.otherForms = {""};
  EXPECT_FALSE(build(noneNamed).reused) << "the refused request let go of what was held";
  EXPECT_TRUE(build(lennardJones).reused);
  EXPECT_TRUE(build(noneNamed).reused);
}

// Which pair has a form, and which form, are both part of the request. (A builder that does not look at the
// forms, so that what is counted is the store alone.)
TEST(nldft_well_and_sampling_fixes, the_kept_field_is_known_by_the_forms_of_the_pairs)
{
  const ForgetTheFieldOnExit forget;
  forgetMolecularField();

  std::size_t built = 0;
  EnergyBackend backend;
  backend.name = "counting";
  backend.molecularEnergyGrid = [&built](const PairInteractions &, const Crystal &, const LinearProbe &probe, uint3 gridSize,
                                         std::size_t, double, const ElectrostaticPotentialGrid *)
  {
    ++built;
    MolecularEnergyGrid grid;
    grid.gridSize = gridSize;
    grid.probe = probe;
    return grid;
  };

  PairInteractions table;
  table.numberOfTypes = 2;
  table.names = {"X", "Y"};
  table.charges = {0.0, 0.0};
  table.parameters.assign(4, PairParameters{3.0, 100.0, 0.0});
  const Crystal framework = oneAtomOfType(1);
  const LinearProbe probe = LinearProbe::singleSite(table, "X").value();

  auto build = [&](const std::vector<std::string> &forms)
  {
    PairInteractions interactions = table;
    interactions.otherForms = forms;
    return buildMolecularField(backend, interactions, framework, probe, uint3{4, 4, 4}, 1, 300.0, false, 1.0e-6);
  };

  EXPECT_FALSE(build({}).reused);
  EXPECT_TRUE(build({"", "", "", ""}).reused);
  EXPECT_FALSE(build({"", "9-6", "9-6", ""}).reused);
  EXPECT_TRUE(build({"", "9-6", "9-6", ""}).reused);
  EXPECT_FALSE(build({"", "exp-6", "exp-6", ""}).reused) << "another form";
  EXPECT_FALSE(build({"exp-6", "", "", ""}).reused) << "the same form on another pair";
  EXPECT_FALSE(build({}).reused);
  EXPECT_EQ(built, 5uz);
}


// ---------------------------------------------------------------------------------------------------------------
// Spheres on one centre in the sampled surface areas.

namespace
{

const std::string reportStem = "nldft_well_and_sampling_fixes_test";

SampledStructure spheres(const UnitCell &cell, const std::vector<std::pair<double3, double>> &centresAndRadii)
{
  SampledStructure structure;
  structure.name = reportStem;
  structure.unitCell = cell;
  for (const auto &[centre, radius] : centresAndRadii)
  {
    structure.positions.push_back(centre);
    structure.radii.push_back(radius);
  }
  return structure;
}

struct ReportCleanup
{
  ~ReportCleanup()
  {
    for (const std::filesystem::directory_entry &entry : std::filesystem::directory_iterator("."))
    {
      if (entry.path().filename().string().starts_with(reportStem + ".")) std::filesystem::remove(entry.path());
    }
  }
};

double integrated(const SampledStructure &structure, std::size_t slices)
{
  Integration_SurfaceArea route;
  route.run(structure, SampledProbe{}, slices);
  return route.surfaceArea;
}

double integratedOnDevice(const SampledStructure &structure, std::size_t slices)
{
  Integration_OpenCL_SurfaceArea route;
  route.run(structure, SampledProbe{}, slices);
  return route.surfaceArea;
}

double areaOfSphere(double radius) { return 4.0 * std::numbers::pi * radius * radius; }

const UnitCell roomyBox(30.0, 30.0, 30.0);
// (a centre with no short binary fraction in it, so that a point of the sphere about it is at the radius from it
// only to rounding)
const double3 somewhere(1.234567, 2.345678, 3.456789);

}  // namespace


// An atom listed twice is one sphere. A point of it is at the radius from the centre of the other copy to within
// rounding, so that asked whether it is inside the other copy by its distance each copy kept about half of its
// points, which half being a matter of the last digit: 1.62 spheres for this centre, 1.82 for one at the origin.
TEST(nldft_well_and_sampling_fixes, an_atom_listed_twice_has_the_surface_of_one_on_the_processor)
{
  const ReportCleanup cleanup;
  const double radius = 1.7;

  for (const double3 &centre : {somewhere, double3(0.0, 0.0, 0.0)})
  {
    const SampledStructure twice = spheres(roomyBox, {{centre, radius}, {centre, radius}});
    // (every point of the first copy is exposed and none of the second, so the grid has no error to allow for but
    // that of adding the weights of its 64 by 64 points: four thousand roundings of 1e-16 at the most)
    EXPECT_NEAR(integrated(twice, 64), areaOfSphere(radius), 1.0e-12 * areaOfSphere(radius));

    // (and every sample of every iteration is exposed: the iterations give one number, and their spread is the root
    // of a difference of two squares that are the same to their rounding of 1e-16)
    MC_SurfaceArea sampled;
    sampled.run(twice, SampledProbe{}, 4, 500);
    EXPECT_NEAR(sampled.surfaceArea, areaOfSphere(radius), 1.0e-12 * areaOfSphere(radius));
    EXPECT_NEAR(sampled.surfaceAreaError, 0.0, 1.0e-7 * areaOfSphere(radius));
  }

  // The second copy a cell further on is the same atom still.
  const SampledStructure aCellApart =
      spheres(roomyBox, {{somewhere, radius}, {somewhere + double3(30.0, 0.0, -30.0), radius}});
  EXPECT_NEAR(integrated(aCellApart, 64), areaOfSphere(radius), 1.0e-12 * areaOfSphere(radius));

  // Three copies are one sphere as two are.
  const SampledStructure thrice = spheres(roomyBox, {{somewhere, radius}, {somewhere, radius}, {somewhere, radius}});
  EXPECT_NEAR(integrated(thrice, 64), areaOfSphere(radius), 1.0e-12 * areaOfSphere(radius));
}

// Of two spheres on one centre the larger covers the smaller, whichever is listed first, and next to other atoms
// a second copy changes nothing: the surface is that of the structure without it.
TEST(nldft_well_and_sampling_fixes, spheres_on_one_centre_are_the_largest_of_them_on_the_processor)
{
  const ReportCleanup cleanup;

  for (const auto &[first, second] : {std::pair{1.2, 1.7}, std::pair{1.7, 1.2}})
  {
    const SampledStructure nested = spheres(roomyBox, {{somewhere, first}, {somewhere, second}});
    EXPECT_NEAR(integrated(nested, 64), areaOfSphere(1.7), 1.0e-12 * areaOfSphere(1.7));
  }

  const double3 neighbour = somewhere + double3(1.1, 0.4, -0.9);
  const SampledStructure once = spheres(roomyBox, {{somewhere, 1.7}, {neighbour, 1.5}});
  const double expected = integrated(once, 96);
  ASSERT_LT(expected, 0.95 * (areaOfSphere(1.7) + areaOfSphere(1.5)));
  for (const SampledStructure &twice : {spheres(roomyBox, {{somewhere, 1.7}, {neighbour, 1.5}, {somewhere, 1.7}}),
                                        spheres(roomyBox, {{somewhere, 1.7}, {somewhere, 1.7}, {neighbour, 1.5}}),
                                        spheres(roomyBox, {{neighbour, 1.5}, {somewhere, 1.7}, {neighbour, 1.5}})})
  {
    // (the same points of the same spheres are counted, in another order of the atoms)
    EXPECT_NEAR(integrated(twice, 96), expected, 1.0e-12 * expected);
  }
}

// The device has the same rule, and so the same surface: in its floats the distance of a point to the centre of the
// other copy fell on the other side of the radius for other points than on the processor (1.75 spheres where the
// processor had 1.62).
TEST(nldft_well_and_sampling_fixes, an_atom_listed_twice_has_the_surface_of_one_on_the_device)
{
  OpenCL::initialize();
  if (!OpenCL::clContext.has_value()) GTEST_SKIP() << "no OpenCL device";
  const ReportCleanup cleanup;
  const double radius = 1.7;
  // (a sphere with nothing near it is all exposed: the area is 4 pi r² with the radius, the products and the sums
  // rounded in floats, of which a hundred roundings are allowed)
  const double inFloats = 100.0 * static_cast<double>(std::numeric_limits<float>::epsilon()) * areaOfSphere(radius);

  for (const double3 &centre : {somewhere, double3(0.0, 0.0, 0.0)})
  {
    const SampledStructure twice = spheres(roomyBox, {{centre, radius}, {centre, radius}});
    EXPECT_NEAR(integratedOnDevice(twice, 64), areaOfSphere(radius), inFloats);
    EXPECT_NEAR(integratedOnDevice(twice, 64), integrated(twice, 64), inFloats);

    MC_OpenCL_SurfaceArea sampled;
    sampled.run(twice, SampledProbe{}, 4, 500);
    EXPECT_NEAR(sampled.surfaceArea, areaOfSphere(radius), inFloats);
  }

  const SampledStructure aCellApart =
      spheres(roomyBox, {{somewhere, radius}, {somewhere + double3(30.0, 0.0, -30.0), radius}});
  EXPECT_NEAR(integratedOnDevice(aCellApart, 64), areaOfSphere(radius), inFloats);

  for (const auto &[first, second] : {std::pair{1.2, 1.7}, std::pair{1.7, 1.2}})
  {
    const SampledStructure nested = spheres(roomyBox, {{somewhere, first}, {somewhere, second}});
    EXPECT_NEAR(integratedOnDevice(nested, 64), areaOfSphere(1.7), inFloats);
  }

  // Written with six digits in one place and with more in another (1/3 and 0.333333 of an edge of 20 Å are 6.7e-6 Å
  // apart), the two copies are two places on the processor, each with the half of its sphere that faces away from the
  // other: one sphere, but for the distance over the diameter. The floats of the device cannot tell the two apart
  // point by point, and it had several percent more.
  for (const double apart : {2.0e-6, 6.7e-6})
  {
    const double3 far(24.123457, 21.634568, 22.845679);
    const SampledStructure rounded =
        spheres(roomyBox, {{far, radius}, {far + apart * double3::normalize(double3(0.3, -0.5, 0.81)), radius}});
    const double allowed = inFloats + areaOfSphere(radius) * apart / (2.0 * radius);
    EXPECT_NEAR(integrated(rounded, 128), areaOfSphere(radius), allowed) << apart;
    EXPECT_NEAR(integratedOnDevice(rounded, 128), areaOfSphere(radius), allowed) << apart;
  }

  // Two spheres that are close and not in one place stay two: half an Å apart they have 1 + d / (2 r) spheres.
  const SampledStructure close =
      spheres(roomyBox, {{somewhere, radius}, {somewhere + double3(0.0, 0.0, 0.5), radius}});
  const double both = areaOfSphere(radius) * (1.0 + 0.5 / (2.0 * radius));
  EXPECT_NEAR(integrated(close, 128), both, 1.0e-2 * both);
  EXPECT_NEAR(integratedOnDevice(close, 128), both, 1.0e-2 * both);

  // Next to another atom the device gives what it gives for the structure without the second copy, to the point.
  const double3 neighbour = somewhere + double3(1.1, 0.4, -0.9);
  const SampledStructure once = spheres(roomyBox, {{somewhere, 1.7}, {neighbour, 1.5}});
  const SampledStructure twice = spheres(roomyBox, {{somewhere, 1.7}, {neighbour, 1.5}, {somewhere, 1.7}});
  const double expected = integratedOnDevice(once, 96);
  EXPECT_DOUBLE_EQ(integratedOnDevice(twice, 96), expected);
  // (and the processor's, to what the floats of the device and a grid of 96 by 96 points allow, as elsewhere)
  EXPECT_NEAR(expected, integrated(twice, 96), 3.0e-3 * expected);
}


// ---------------------------------------------------------------------------------------------------------------
// The sampled routes on the device.

namespace
{

SampledStructure randomSpheres(std::size_t seed, std::size_t count, double radius)
{
  const UnitCell cell(10.0, 10.0, 10.0);
  RandomNumber random{std::optional<std::size_t>(seed)};
  std::vector<std::pair<double3, double>> atoms;
  for (std::size_t i = 0; i < count; ++i)
  {
    atoms.push_back({cell.cell * double3(random.uniform(), random.uniform(), random.uniform()), radius});
  }
  return spheres(cell, atoms);
}

cl_context contextOn(cl_device_id device, cl_int *err)
{
  cl_platform_id platform = nullptr;
  if (clGetDeviceInfo(device, CL_DEVICE_PLATFORM, sizeof(platform), &platform, nullptr) == CL_SUCCESS &&
      platform != nullptr)
  {
    const cl_context_properties properties[] = {CL_CONTEXT_PLATFORM,
                                                reinterpret_cast<cl_context_properties>(platform), 0};
    return clCreateContext(properties, 1, &device, nullptr, nullptr, err);
  }
  return clCreateContext(nullptr, 1, &device, nullptr, nullptr, err);
}

// A second context on the device in use, with a queue of its own, in the place of the first for the scope: what
// setting OpenCL up again leaves behind for a route that was made before.
class AnotherContext
{
 public:
  AnotherContext() : context_(OpenCL::clContext), queue_(OpenCL::clCommandQueue)
  {
    cl_int err = CL_SUCCESS;
    other_ = contextOn(OpenCL::clDeviceId.value(), &err);
    if (err == CL_SUCCESS) otherQueue_ = clCreateCommandQueue(other_, OpenCL::clDeviceId.value(), 0, &err);
    made_ = err == CL_SUCCESS && other_ != nullptr && otherQueue_ != nullptr;
    if (made_)
    {
      OpenCL::clContext = other_;
      OpenCL::clCommandQueue = otherQueue_;
    }
  }
  ~AnotherContext()
  {
    OpenCL::clContext = context_;
    OpenCL::clCommandQueue = queue_;
    if (otherQueue_ != nullptr) clReleaseCommandQueue(otherQueue_);
    if (other_ != nullptr) clReleaseContext(other_);
  }
  AnotherContext(const AnotherContext &) = delete;
  AnotherContext &operator=(const AnotherContext &) = delete;

  bool made() const { return made_; }

 private:
  std::optional<cl_context> context_;
  std::optional<cl_command_queue> queue_;
  cl_context other_{nullptr};
  cl_command_queue otherQueue_{nullptr};
  bool made_{false};
};

// Takes the device away for the scope, as on a machine without one, and gives it back afterwards.
class WithoutDevice
{
 public:
  WithoutDevice() : context_(OpenCL::clContext), device_(OpenCL::clDeviceId), queue_(OpenCL::clCommandQueue)
  {
    OpenCL::clContext.reset();
    OpenCL::clDeviceId.reset();
    OpenCL::clCommandQueue.reset();
  }
  ~WithoutDevice()
  {
    OpenCL::clContext = context_;
    OpenCL::clDeviceId = device_;
    OpenCL::clCommandQueue = queue_;
  }

 private:
  std::optional<cl_context> context_;
  std::optional<cl_device_id> device_;
  std::optional<cl_command_queue> queue_;
};

}  // namespace


// The kernel of the bent way stacks four levels of bending and cut a deeper request down to four without a word,
// so that asked for six the device answered for four. A way bent deeper than the kernel can stack is bent on the
// processor: it is the processor's answer, in its doubles and with its random numbers, to the last digit.
TEST(nldft_well_and_sampling_fixes, a_way_bent_deeper_than_the_device_stacks_is_bent_on_the_processor)
{
  OpenCL::initialize();
  if (!samplingOpenCLAvailable()) GTEST_SKIP() << "no OpenCL device";

  const SampledStructure structure = randomSpheres(31, 24, 1.2);
  RandomNumber random{std::optional<std::size_t>(32)};
  std::vector<double3> origins, displacements;
  std::vector<std::uint32_t> seeds;
  for (std::size_t i = 0; i < 200; ++i)
  {
    origins.push_back(structure.unitCell.cell * double3(random.uniform(), random.uniform(), random.uniform()));
    displacements.push_back(6.0 * random.uniform() * random.randomVectorOnUnitSphere());
    seeds.push_back(static_cast<std::uint32_t>(1000 + i));
  }

  for (const std::size_t depth : {5uz, 6uz})
  {
    std::vector<SampledWay> onProcessor(origins.size()), onDevice(origins.size());
    samplingBackendCPU().widestWays(structure, origins, displacements, seeds, depth, onProcessor);
    samplingBackendOpenCL().widestWays(structure, origins, displacements, seeds, depth, onDevice);

    std::size_t different = 0;
    for (std::size_t i = 0; i < origins.size(); ++i)
    {
      if (onDevice[i].radius != onProcessor[i].radius || onDevice[i].position.x != onProcessor[i].position.x ||
          onDevice[i].position.y != onProcessor[i].position.y || onDevice[i].position.z != onProcessor[i].position.z)
      {
        ++different;
      }
    }
    EXPECT_EQ(different, 0uz) << "depth " << depth;

    // What was wrong, as it showed: asked for more than four levels the device gave what it gives for four, to the
    // last digit and for every way, where on the processor the further levels do find wider ways.
    std::vector<SampledWay> fourOnProcessor(origins.size()), fourOnDevice(origins.size());
    samplingBackendCPU().widestWays(structure, origins, displacements, seeds, 4, fourOnProcessor);
    samplingBackendOpenCL().widestWays(structure, origins, displacements, seeds, 4, fourOnDevice);
    std::size_t widerOnProcessor = 0;
    std::size_t asForFourOnDevice = 0;
    for (std::size_t i = 0; i < origins.size(); ++i)
    {
      if (onProcessor[i].radius > fourOnProcessor[i].radius) ++widerOnProcessor;
      if (onDevice[i].radius == fourOnDevice[i].radius) ++asForFourOnDevice;
    }
    EXPECT_GT(widerOnProcessor, 0uz) << "depth " << depth;
    EXPECT_LT(asForFourOnDevice, origins.size()) << "depth " << depth;
  }

  // Up to four levels the device answers itself, in floats: not the processor's doubles to the last digit, and
  // within what its floats allow of the straight ways where nothing bends.
  std::vector<SampledWay> onProcessor(origins.size()), onDevice(origins.size());
  samplingBackendCPU().widestWays(structure, origins, displacements, seeds, 0, onProcessor);
  samplingBackendOpenCL().widestWays(structure, origins, displacements, seeds, 0, onDevice);
  std::size_t toTheLastDigit = 0;
  for (std::size_t i = 0; i < origins.size(); ++i)
  {
    EXPECT_NEAR(onDevice[i].radius, onProcessor[i].radius, 2.0e-3) << i;
    if (onDevice[i].radius == onProcessor[i].radius) ++toTheLastDigit;
  }
  EXPECT_LT(toTheLastDigit, origins.size());
}

// A range below nought gave bins of a width below nought: the whole sampling was done, nothing was drawn, and the
// curve was written against diameters below nought. It is refused before anything is sampled, as a range that is
// not a number or has no end is; a range of nought stays the empty one it was.
TEST(nldft_well_and_sampling_fixes, a_pore_size_range_below_nought_is_refused)
{
  const ReportCleanup cleanup;
  const SampledStructure structure = spheres(UnitCell(20.0, 20.0, 20.0), {{double3(10.0, 10.0, 10.0), 2.0}});
  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double withoutEnd = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});

  MC_PoreSizeDistribution route(5);
  for (const double range : {-5.0, -1.0e-300, notANumber, withoutEnd, -withoutEnd})
  {
    EXPECT_THROW(route.run(structure, 10, std::size_t{1}, range), std::invalid_argument) << range;
    EXPECT_FALSE(std::filesystem::exists(reportStem + ".mc.psd.cpu.txt")) << range;
  }
  EXPECT_NO_THROW(route.run(structure, 10, std::size_t{1}, 0.0));
  EXPECT_NO_THROW(route.run(structure, 10, std::size_t{1}, 5.0));
  EXPECT_NO_THROW(route.run(structure, 10, std::size_t{1}, std::nullopt));

  OpenCL::initialize();
  if (!OpenCL::clContext.has_value()) return;
  MC_OpenCL_PoreSizeDistribution onDevice(5);
  for (const double range : {-5.0, notANumber, withoutEnd})
  {
    EXPECT_THROW(onDevice.run(structure, 10, std::size_t{1}, range), std::invalid_argument) << range;
    EXPECT_FALSE(std::filesystem::exists(reportStem + ".mc.psd.gpu.txt")) << range;
  }
  EXPECT_NO_THROW(onDevice.run(structure, 10, std::size_t{1}, 0.0));
  EXPECT_NO_THROW(onDevice.run(structure, 10, std::size_t{1}, 5.0));
}

// A route makes its program and its kernel when it is made, in the context there is then. After OpenCL is set up
// again the buffers of a run are of another context than that kernel, and the device refuses the one with the
// other. The route makes its kernel again for the context there is, in the new one and back in the old.
TEST(nldft_well_and_sampling_fixes, a_device_route_made_in_one_context_runs_in_the_next)
{
  OpenCL::initialize();
  if (!OpenCL::clContext.has_value() || !OpenCL::clDeviceId.has_value()) GTEST_SKIP() << "no OpenCL device";
  const ReportCleanup cleanup;

  const SampledStructure pair =
      spheres(roomyBox, {{double3(15.0, 15.0, 14.0), 2.0}, {double3(15.0, 15.0, 16.0), 2.0}});
  const double expected = 2.0 * areaOfSphere(2.0) * 0.75;

  Integration_OpenCL_SurfaceArea integration;
  MC_OpenCL_SurfaceArea sampled;
  MC_OpenCL_PoreSizeDistribution poreSizes(5);
  integration.run(pair, SampledProbe{}, 64);
  const double inTheFirst = integration.surfaceArea;
  EXPECT_NEAR(inTheFirst, expected, 1.0e-3 * expected);

  {
    const AnotherContext another;
    if (!another.made()) GTEST_SKIP() << "no second context on this device";

    EXPECT_NO_THROW(integration.run(pair, SampledProbe{}, 64));
    EXPECT_DOUBLE_EQ(integration.surfaceArea, inTheFirst);

    EXPECT_NO_THROW(sampled.run(pair, SampledProbe{}, 4, 2000));
    EXPECT_NEAR(sampled.surfaceArea, expected, 0.05 * expected);

    EXPECT_NO_THROW(poreSizes.run(pair, 50, std::size_t{16}, 10.0));
    EXPECT_GT(poreSizes.histogram_cummulative[0], 0.0);
  }

  // Back in the first context, with kernels that are now of the second.
  EXPECT_NO_THROW(integration.run(pair, SampledProbe{}, 64));
  EXPECT_DOUBLE_EQ(integration.surfaceArea, inTheFirst);
  EXPECT_NO_THROW(sampled.run(pair, SampledProbe{}, 4, 2000));
  EXPECT_NEAR(sampled.surfaceArea, expected, 0.05 * expected);
  EXPECT_NO_THROW(poreSizes.run(pair, 50, std::size_t{16}, 10.0));
  EXPECT_GT(poreSizes.histogram_cummulative[0], 0.0);
}

// A route made before there was a device has no kernel, and makes one when it is run where there is a device; where
// there is none it still says so.
TEST(nldft_well_and_sampling_fixes, a_device_route_made_before_the_device_runs_once_there_is_one)
{
  OpenCL::initialize();
  if (!OpenCL::clContext.has_value() || !OpenCL::clDeviceId.has_value()) GTEST_SKIP() << "no OpenCL device";
  const ReportCleanup cleanup;

  const SampledStructure pair =
      spheres(roomyBox, {{double3(15.0, 15.0, 14.0), 2.0}, {double3(15.0, 15.0, 16.0), 2.0}});
  const double expected = 2.0 * areaOfSphere(2.0) * 0.75;

  std::optional<Integration_OpenCL_SurfaceArea> integration;
  std::optional<MC_OpenCL_SurfaceArea> sampled;
  std::optional<MC_OpenCL_PoreSizeDistribution> poreSizes;
  {
    const WithoutDevice withoutDevice;
    integration.emplace();
    sampled.emplace();
    poreSizes.emplace(5);
    EXPECT_THROW(integration->run(pair, SampledProbe{}, 64), std::runtime_error);
    EXPECT_THROW(sampled->run(pair, SampledProbe{}, 4, 100), std::runtime_error);
    EXPECT_THROW(poreSizes->run(pair, 10, std::size_t{4}, 10.0), std::runtime_error);
  }

  EXPECT_NO_THROW(integration->run(pair, SampledProbe{}, 64));
  EXPECT_NEAR(integration->surfaceArea, expected, 1.0e-3 * expected);
  EXPECT_NO_THROW(sampled->run(pair, SampledProbe{}, 4, 2000));
  EXPECT_NEAR(sampled->surfaceArea, expected, 0.05 * expected);
  EXPECT_NO_THROW(poreSizes->run(pair, 50, std::size_t{16}, 10.0));
  EXPECT_GT(poreSizes->histogram_cummulative[0], 0.0);
}


// ---------------------------------------------------------------------------------------------------------------
// The widest percolating path.

namespace
{

// The widest percolating path as it was found before the sets were kept shallow: no way to a representative is
// shortened, and of two sets that meet the second is always hung under the first.
PercolatingPath widestPathByThePlainUnionFind(const VoronoiNetwork &network, std::span<const std::size_t> nodes)
{
  PercolatingPath path;
  if (network.nodes.empty() || network.edges.empty() || nodes.empty()) return path;

  std::vector<char> inSubset(network.nodes.size(), 0);
  for (std::size_t node : nodes) inSubset[node] = 1;

  auto passable = [&](const VoronoiEdge &edge)
  { return std::min({edge.radius, network.nodes[edge.from].radius, network.nodes[edge.to].radius}); };

  std::vector<std::size_t> order;
  for (std::size_t i = 0; i < network.edges.size(); ++i)
  {
    const VoronoiEdge &edge = network.edges[i];
    if (inSubset[edge.from] != 0 && inSubset[edge.to] != 0) order.push_back(i);
  }
  std::sort(order.begin(), order.end(),
            [&](std::size_t a, std::size_t b) { return passable(network.edges[a]) > passable(network.edges[b]); });

  std::vector<std::size_t> parent(network.nodes.size());
  std::iota(parent.begin(), parent.end(), std::size_t{0});
  std::vector<int3> offset(network.nodes.size(), int3(0, 0, 0));
  auto find = [&](std::size_t x) -> std::pair<std::size_t, int3>
  {
    int3 accumulated(0, 0, 0);
    while (parent[x] != x)
    {
      accumulated += offset[x];
      x = parent[x];
    }
    return {x, accumulated};
  };

  std::vector<std::size_t> percolatingMembers;
  for (std::size_t index : order)
  {
    const VoronoiEdge &edge = network.edges[index];
    const double width = passable(edge);
    if (width <= 0.0) break;
    if (path.percolates && width < path.radius) break;

    auto [rootFrom, accFrom] = find(edge.from);
    auto [rootTo, accTo] = find(edge.to);
    if (rootFrom == rootTo)
    {
      const int3 net = accFrom + edge.delta - accTo;
      if (net.x != 0 || net.y != 0 || net.z != 0)
      {
        if (!path.percolates)
        {
          path.percolates = true;
          path.limitingEdge = index;
          path.radius = width;
        }
        percolatingMembers.push_back(edge.from);
      }
    }
    else
    {
      parent[rootTo] = rootFrom;
      offset[rootTo] = accFrom + edge.delta - accTo;
    }
  }
  if (!path.percolates) return path;

  std::set<std::size_t> percolatingRoots;
  for (std::size_t member : percolatingMembers) percolatingRoots.insert(find(member).first);
  for (std::size_t node : nodes)
  {
    if (percolatingRoots.contains(find(node).first)) path.componentNodes.push_back(node);
  }
  return path;
}

VoronoiNode nodeOfRadius(double radius)
{
  VoronoiNode node;
  node.position = double3(0.0, 0.0, 0.0);
  node.fractional = double3(0.0, 0.0, 0.0);
  node.radius = radius;
  node.maximalRadius = radius;
  return node;
}

VoronoiEdge edgeBetween(std::size_t from, std::size_t to, int3 delta, double radius)
{
  VoronoiEdge edge;
  edge.from = from;
  edge.to = to;
  edge.delta = delta;
  edge.radius = radius;
  edge.length = 1.0;
  return edge;
}

// A network of nodes and edges drawn at random, the edges crossing the cell boundary one time in three along each
// axis and listed both ways, as a builder lists them. Some nodes are narrower than their edges, so that widths
// tie; some edges are buried.
VoronoiNetwork randomNetwork(RandomNumber &random, std::size_t numberOfNodes, std::size_t numberOfEdges)
{
  VoronoiNetwork network;
  network.unitCell = UnitCell(10.0, 10.0, 10.0);
  for (std::size_t i = 0; i < numberOfNodes; ++i) network.nodes.push_back(nodeOfRadius(0.5 + 2.5 * random.uniform()));

  auto across = [&]() -> int
  {
    const double u = random.uniform();
    return u < 1.0 / 6.0 ? -1 : u < 1.0 / 3.0 ? 1 : 0;
  };
  for (std::size_t i = 0; i < numberOfEdges; ++i)
  {
    const std::size_t from = random.integer(0, numberOfNodes - 1);
    const std::size_t to = random.integer(0, numberOfNodes - 1);
    const int3 delta(across(), across(), across());
    const double radius = random.uniform() < 0.05 ? -0.1 : 0.2 + 2.8 * random.uniform();
    network.edges.push_back(edgeBetween(from, to, delta, radius));
    network.edges.push_back(edgeBetween(to, from, int3(0, 0, 0) - delta, radius));
  }
  return network;
}

}  // namespace


// Keeping the sets shallow changes how a representative is reached and which of two becomes the representative,
// and nothing that is read off: whether a path percolates, the edge that closes it, its radius and the nodes on it
// are those of the plain union-find, on networks whose edges cross the boundary in every direction and on parts
// of them.
TEST(nldft_well_and_sampling_fixes, the_widest_percolating_path_is_that_of_the_plain_union_find)
{
  RandomNumber random{std::optional<std::size_t>(106)};
  std::size_t percolating = 0;
  std::size_t notPercolating = 0;
  for (std::size_t trial = 0; trial < 400; ++trial)
  {
    const std::size_t numberOfNodes = random.integer(1, 60);
    const std::size_t numberOfEdges = random.integer(0, 2 * numberOfNodes);
    const VoronoiNetwork network = randomNetwork(random, numberOfNodes, numberOfEdges);

    std::vector<std::size_t> nodes;
    const bool everyNode = random.uniform() < 0.5;
    for (std::size_t node = 0; node < numberOfNodes; ++node)
    {
      if (everyNode || random.uniform() < 0.7) nodes.push_back(node);
    }

    const PercolatingPath expected = widestPathByThePlainUnionFind(network, nodes);
    const PercolatingPath path = widestPercolatingPath(network, nodes);

    ASSERT_EQ(path.percolates, expected.percolates) << "trial " << trial;
    (expected.percolates ? percolating : notPercolating) += 1;
    if (!expected.percolates) continue;
    EXPECT_EQ(path.limitingEdge, expected.limitingEdge) << "trial " << trial;
    EXPECT_EQ(path.radius, expected.radius) << "trial " << trial;
    EXPECT_EQ(path.componentNodes, expected.componentNodes) << "trial " << trial;
  }
  // (the networks are of both kinds, or nothing was compared)
  EXPECT_GT(percolating, 50uz);
  EXPECT_GT(notPercolating, 50uz);
}

namespace
{

// A chain of nodes, each joined to the next by an edge that crosses the boundary along a for one edge in three and
// back along b for another, the widest edges at the far end or at the near one. Two edges lead from the last node
// back to the first: a wider one by which the chain closes on itself in the cell it started in, and a narrower one
// that closes it a cell further along c.
struct Chain
{
  VoronoiNetwork network;
  std::size_t closesOnItself{0};
  std::size_t closesACellOn{0};
};

Chain chainOf(std::size_t numberOfNodes, bool widestAtTheFarEnd)
{
  Chain chain;
  chain.network.unitCell = UnitCell(10.0, 10.0, 10.0);
  chain.network.nodes.assign(numberOfNodes, nodeOfRadius(5.0));

  int3 along(0, 0, 0);
  for (std::size_t k = 0; k + 1 < numberOfNodes; ++k)
  {
    const int3 delta = k % 3 == 0 ? int3(1, 0, 0) : k % 3 == 1 ? int3(0, -1, 0) : int3(0, 0, 0);
    along += delta;
    const double place = static_cast<double>(k) / static_cast<double>(numberOfNodes);
    chain.network.edges.push_back(edgeBetween(k, k + 1, delta, widestAtTheFarEnd ? 2.0 + place : 3.0 - place));
  }
  // The edges are listed in no order, the same one for either end, so that sorting them by width is the same work
  // for both.
  RandomNumber random{std::optional<std::size_t>(numberOfNodes)};
  for (std::size_t k = chain.network.edges.size(); k > 1; --k)
  {
    std::swap(chain.network.edges[k - 1], chain.network.edges[random.integer(0, k - 1)]);
  }
  chain.closesOnItself = chain.network.edges.size();
  chain.network.edges.push_back(edgeBetween(numberOfNodes - 1, 0, int3(0, 0, 0) - along, 1.5));
  chain.closesACellOn = chain.network.edges.size();
  chain.network.edges.push_back(edgeBetween(numberOfNodes - 1, 0, int3(0, 0, 1) - along, 1.0));
  return chain;
}

}  // namespace


// The offsets along a chain add up over thousands of edges, and are still what they add up to after the ways to
// the representative have been shortened: the loop that comes back to the cell it left is no way through, and the
// one that comes back a cell further on is.
TEST(nldft_well_and_sampling_fixes, the_offsets_along_a_long_chain_survive_the_shortening_of_its_paths)
{
  const std::size_t numberOfNodes = 5000;
  std::vector<std::size_t> all(numberOfNodes);
  std::iota(all.begin(), all.end(), std::size_t{0});

  for (const bool widestAtTheFarEnd : {true, false})
  {
    const Chain chain = chainOf(numberOfNodes, widestAtTheFarEnd);

    const PercolatingPath path = widestPercolatingPath(chain.network, all);
    ASSERT_TRUE(path.percolates);
    EXPECT_EQ(path.limitingEdge, chain.closesACellOn);
    EXPECT_DOUBLE_EQ(path.radius, 1.0);
    EXPECT_EQ(path.componentNodes, all);

    const PercolatingPath expected = widestPathByThePlainUnionFind(chain.network, all);
    EXPECT_EQ(path.limitingEdge, expected.limitingEdge);
    EXPECT_EQ(path.componentNodes, expected.componentNodes);

    const PoreDiameters diameters = PoreDiameters::compute(chain.network);
    EXPECT_DOUBLE_EQ(diameters.freeSphereDiameter, 2.0);
    EXPECT_DOUBLE_EQ(diameters.includedAlongFreePathDiameter, 10.0);
  }
}

namespace
{

double secondsForTheWidestPath(const VoronoiNetwork &network, std::span<const std::size_t> nodes)
{
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  const PercolatingPath path = widestPercolatingPath(network, nodes);
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
  EXPECT_TRUE(path.percolates);
  EXPECT_EQ(path.componentNodes.size(), nodes.size());
  return seconds;
}

}  // namespace


// A chain taken from its far end hung every set under the node that came next, and left the first node of the
// chain at the top of a set as deep as the chain is long: reading the sets off at the end then walked the square
// of the number of nodes, 3.2e9 links for the eighty thousand here, where the same chain taken from its near end
// walked eighty thousand. With the sets kept shallow the order of the edges is no part of the cost.
TEST(nldft_well_and_sampling_fixes, a_chain_costs_the_same_from_either_end)
{
  const std::size_t numberOfNodes = 80000;
  std::vector<std::size_t> all(numberOfNodes);
  std::iota(all.begin(), all.end(), std::size_t{0});

  const Chain widestNear = chainOf(numberOfNodes, false);
  const Chain widestFar = chainOf(numberOfNodes, true);

  // The shortest of five runs of each, taken in turn: a run is as long as it takes and whatever else the machine
  // was doing besides.
  double fromTheNearEnd = secondsForTheWidestPath(widestNear.network, all);
  double fromTheFarEnd = secondsForTheWidestPath(widestFar.network, all);
  for (int run = 1; run < 5; ++run)
  {
    fromTheNearEnd = std::min(fromTheNearEnd, secondsForTheWidestPath(widestNear.network, all));
    fromTheFarEnd = std::min(fromTheFarEnd, secondsForTheWidestPath(widestFar.network, all));
  }

  // Both orders sort the same edges and make the same number of sets into one, so that the times are each other's
  // but for what the machine did besides: a factor of ten is allowed for that, and a millisecond for a clock that
  // is coarse. Half the square of the number of nodes is forty thousand times the number of nodes.
  EXPECT_LT(fromTheFarEnd, 10.0 * std::max(fromTheNearEnd, 1.0e-3))
      << "from the near end " << fromTheNearEnd << " s, from the far end " << fromTheFarEnd << " s";
}
