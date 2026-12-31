module;

module commandline;

import std;

import build_info;

import archive;
import int3;
import uint3;
import double3;
import threadpool;
import stringutils;
import hdf5;
import input_reader;
import framework;
import forcefield;
import cif_reader;
import atom;
import opencl;
import structure_input;
import crystal;
import pair_interactions;
import sampled_structure;
import mc_void_fraction;
import mc_surface_area;
import mc_pore_size_distribution;
import mc_pore_diameters;
import mc_pore_volume;
import mc_channels;
import mc_window_shape;
import mc_blocking_pockets;
import sampled_roadmap;
import sampling_backend;
import mc_backend;
import mc_opencl_backend;
import mc_opencl_void_fraction;
import mc_opencl_surface_area;
import mc_opencl_pore_size_distribution;
import energy_opencl_void_fraction;
import energy_opencl_surface_area;
import energy_void_fraction;
import integration_surface_area;
import integration_opencl_surface_area;
import getopt;
import finite_value;
import interpolation_energy_grid;
import lammps_reader;
import amber_prmtop_reader;
import pore_size_distribution_ban_vlugt;
import grid_pore_size;
import opencl_clearance_grid;
import grid_connected_components;
import opencl_pore_analysis;
import opencl_void_fraction;
import opencl_surface_area;
import opencl_pore_size_distribution;
import opencl_blocking_spheres;
import energy_backend;
import energy_opencl_backend;
import energy_opencl_probe_energy_grid;
import energy_shared_energy_barrier;
import energy_shared_linear_probe;
import energy_shared_molecular_energy_barrier;
import energy_shared_molecular_void_fraction;
import energy_shared_molecular_surface_area;
import energy_shared_well_surface;
import energy_shared_bet_surface_area;
import energy_shared_blocking_mask;
import energy_shared_energy_backend;
import energy_shared_probe_energy_grid;
import blocking_spheres;
import energy_shared_pore_size_distribution;
import energy_shared_pore_analysis;
import energy_shared_pore_volume;
import energy_shared_blocking_spheres;
import energy_shared_tessellation;
import units;
import voronoi_pore_diameters;
import voronoi_channels;
import voronoi_surface_area;
import voronoi_accessible_volume;
import voronoi_blocking_spheres;
import voronoi_pore_size_distribution;
import apollonius_pore_analysis;
import apollonius_pore_size_distribution;
import apollonius_surface_area;
import apollonius_accessible_volume;
import apollonius_blocking_spheres;
import brute_force_validation;
#ifdef BUILD_LIBTORCH
import libtorch_test;
#endif
#if !(defined(__has_include) && __has_include(<mdspan>))
import mdspan;
#endif


void CommandLine::run(int argc, char *argv[])
{
  // variables modified by command-line switches
  // (the thread count in the type the option is parsed to and the thread pool takes: an 'unsigned long' is 32 bits
  // wide on 64-bit Windows, where a count of 2^32 was stored as zero threads)
  std::size_t num_threads = 1;
  bool use_gridbased_methods{false};
  bool use_geometric_methods{false};
  bool use_monte_carlo_methods{false};
  bool use_energy_methods{false};
  bool use_integration_methods{false};
  bool use_voronoi{false};
  bool use_apollonius{false};
  bool use_cpu{false};
  bool use_gpu{false};
  std::bitset<CommandLine::State::Last> state;
  std::string input_files;
  std::optional<std::size_t> number_of_iterations{};
  std::optional<std::size_t> number_of_inner_steps{};
  std::optional<double> minimum_range{};
  std::optional<double> maximum_range{};
  std::optional<std::string> probe_atom_name{};  // user label, e.g. "Ar" or "probe-Ar"
  std::optional<double> probe_size{};
  std::optional<double> probe_strength{};
  // Ephemeral analysis probe (option B): type name in PairInteractions, display/file label.
  std::optional<std::string> ephemeral_probe_type{};
  double well_depth_factor{ 1.0 };
  double iso_value{ 0.0 };
  double temperature{ 298.0 };
  bool temperature_set{ false };
  bool apply_blocking{ true };
  double blocking_threshold{ 30.0 };
  std::optional<std::string> psd_floor_probe{};
  double brute_force_spacing{ 0.15 };
  std::size_t brute_force_samples{ 20000 };
  std::size_t brute_force_points{ 4000000 };
  bool brute_force_skip_excluded{ false };
  std::optional<std::string> molecule_name{};
  std::size_t number_of_orientations{ 128 };
  CIFReader::UseChargesFrom charges_from{CIFReader::UseChargesFrom::CIF_File};
  std::optional<CIFReader::UseChargesFrom> pacman_charge_type{};
  uint3 gridSize{128, 128, 128};
  std::optional<std::size_t> number_of_slices{ };
  std::optional<std::size_t> number_of_bins{ };
  std::vector<std::size_t> pseudoAtomsGrid;
  ForceFieldSettings::InterpolationScheme order{ForceFieldSettings::InterpolationScheme::Tricubic};
  ForceFieldSettings::InterpolationGridType gridType{ForceFieldSettings::InterpolationGridType::LennardJones};
  std::optional<ForceField> forceField{};
  Framework framework{};
  std::optional<std::string> from_lammps_data{};
  std::optional<std::string> from_lammps_input{};
  std::string from_lammps_output{"raspa-from-lammps"};
  std::optional<std::string> from_prmtop{};
  std::optional<std::string> prmtop_coordinates{};
  std::optional<std::string> conversion_output{};
  std::optional<double> prmtop_cutoff{};
  std::optional<std::string> prmtop_truncation{};
  std::optional<double> prmtop_switching_distance{};


  // Which build this is: the commit it was made from and when it was compiled, so that a result can be
  // traced back to the source that produced it. The same text heads every output file.
  const std::string versionText = BuildInfo::summary();

  // A count given on the command line: a whole positive number ('-1' wrapped to the largest count in std::stoul, and
  // a count of zero ran nothing, or divided by it)
  const auto positiveCount = [](std::string const &arg, std::string_view option) -> std::size_t
  {
    std::size_t parsed = 0;
    const auto [end, error] = std::from_chars(arg.data(), arg.data() + arg.size(), parsed);
    if (error != std::errc{} || end != arg.data() + arg.size() || parsed == 0)
    {
      throw std::runtime_error(std::format("Invalid {}: expected a positive integer, got '{}'", option, arg));
    }
    return parsed;
  };

  // A number given on the command line: the whole argument, and finite (std::stod took '1.5abc' for 1.5 and 'inf' or
  // 'nan' as they are, which went on into grid spacings, Boltzmann factors and cut-offs)
  const auto finiteNumber = [](std::string const &arg, std::string_view option) -> double
  {
    double parsed = 0.0;
    std::size_t end = 0;
    try
    {
      parsed = std::stod(arg, &end);
    }
    catch (const std::logic_error &)
    {
      end = 0;
    }
    if (end == 0 || arg.find_first_not_of(" \t", end) != std::string::npos || !isFiniteValue(parsed))
    {
      throw std::runtime_error(std::format("Invalid {}: expected a finite number, got '{}'", option, arg));
    }
    return parsed;
  };
  const auto positiveNumber = [&finiteNumber](std::string const &arg, std::string_view option) -> double
  {
    const double parsed = finiteNumber(arg, option);
    if (!(parsed > 0.0))
    {
      throw std::runtime_error(std::format("Invalid {}: expected a positive value, got '{}'", option, arg));
    }
    return parsed;
  };
  const auto nonNegativeNumber = [&finiteNumber](std::string const &arg, std::string_view option) -> double
  {
    const double parsed = finiteNumber(arg, option);
    if (parsed < 0.0)
    {
      throw std::runtime_error(std::format("Invalid {}: expected a non-negative value, got '{}'", option, arg));
    }
    return parsed;
  };

  // definition of command-line switches
  using argparser = argparser::argparser;
  argparser opt(argc, argv);
  opt.info(versionText, argv[0])
      // register command-line switches that execute
      // the built-in help display
      .help({"-h", "--help"}, "Display this help")
      .reg({"--version"}, argparser::no_argument, "Show the version, the git commit and the compilation date",
           [&versionText](std::string const &)
           {
             std::cout << versionText << std::endl;
             std::exit(0);
           })
      // register command-line switches that modify
      // a variable according to the argument given
      .reg({"-N", "--number-of-iterations"},
           "NUM_ITERATIONS",  // will be used in help to illustrate the argument
           argparser::required_argument,
           "Set number of iterations",  // will be displayed in help
           [&](std::string const &arg) { number_of_iterations = positiveCount(arg, "--number-of-iterations"); })
      .reg({"-M", "--number-of-inner-steps"},
           "NUM_INNER_ITERATIONS",  // will be used in help to illustrate the argument
           argparser::required_argument,
           "Set number of inner steps",  // will be displayed in help
           [&](std::string const &arg) { number_of_inner_steps = positiveCount(arg, "--number-of-inner-steps"); })
      .reg({"--threads"},
           "NUM_THREADS",  // will be used in help to illustrate the argument
           argparser::required_argument,
           "Set number of threads the analyses may run on (default 1, one thread)",
           [&](std::string const &arg) { num_threads = positiveCount(arg, "--threads"); })
      .reg({"-f", "--force-field"},
           "FILE_NAME",  // will be used in help to illustrate the argument
           argparser::required_argument,
           "Sets the force field",  // will be displayed in help
           [&forceField](std::string const &arg)
           {
             forceField = ForceField(arg);
             std::cout << "filename: " << arg << std::endl;
           })
      // register command-line switch that doesn't
      // expect an argument
      .reg({"-t", "--opencl-test"}, argparser::no_argument, "Show detected opencl devices",
           [](std::string const &)
           {
             std::cout << OpenCL::printBestOpenCLDevice();
             std::exit(0);
           })
      .reg({"-s", "--surface-area"}, argparser::no_argument,
           "Compute surface area (nitrogen geometry; helium labels reachable vs sealed for the geometric routes)",
           [&state](std::string const &) { state.set(State::SurfaceArea); })
      .reg({"-v", "--void-fraction"}, argparser::no_argument, "Compute void fraction",
           [&state](std::string const &) { state.set(State::VoidFraction); })
      .reg({"--well-surface"}, argparser::no_argument,
           "Compute the adsorption surface: the well-floor contact sheet of the probe, extracted from the "
           "Apollonius distance field and refined onto the analytic energy minimum. Where a surface area at "
           "a fixed energy level says how much room a molecule may not enter, this says how much it can sit "
           "on. With --molecule the probe has a shape: the energy is the orientational free energy and the "
           "contact is that of the best-fitting way round. A charged probe acts on the framework's Ewald "
           "potential, which deepens and turns the wells but takes no part in the contact",
           [&state](std::string const &) { state.set(State::WellSurface); })
      .reg({"--bet"}, argparser::no_argument,
           "Predict the BET nitrogen surface area from the well-surface contact sheet and the energy-grid Henry "
           "coefficient, fitted in a Rouquerol-consistent window of P/P0. Default temperature 77.355 K",
           [&state](std::string const &) { state.set(State::BET); })
      .reg({"--no-blocking"}, argparser::no_argument,
           "Leave inaccessible cages in the energy landscape, the well surface and the BET area. By default the "
           "exact surface-area route's blocking spheres are applied automatically",
           [&apply_blocking](std::string const &) { apply_blocking = false; })
      .reg({"-p", "--pore-size-distribution"}, argparser::no_argument, "Compute pore size distribution",
           [&state](std::string const &) { state.set(State::PSD); })
      .reg({"--psd-peaks"}, argparser::no_argument,
           "Compute only the discrete pore-size peaks (room diameters and void fraction at each), without the "
           "continuous wall-corrugation curve. Much cheaper than --pore-size-distribution on large cells",
           [&state](std::string const &) { state.set(State::PSDPeaks); })
      .reg({"--pore-size-distribution-probe-floor"}, argparser::required_argument,
           "Floor of the primary PSD curve. Default (flag omitted) is zero-probe hybrid: fill helium-sealed "
           "pockets with blocking spheres, then report the bare pore-size distribution of the remaining void. "
           "Pass a probe name (e.g. He) for the probe-occupiable curve, flat below that probe's diameter",
           [&psd_floor_probe](std::string const &arg) { psd_floor_probe = arg; })
      .reg({"--pore-size-distribution-ban-vlugt"}, argparser::no_argument,
           "Use pore size distribution method from Ban, Vlugt paper",
           [&state](std::string const &){state.set(State::PSD_BV);})
      .reg({"--pore-analysis"}, argparser::no_argument,
           "Compute the pore diameters Di, Df and Dif and the channel/pocket analysis (as zeo++ -res and -chan); "
           "geometric routes use helium by default for channels/pockets",
           [&state](std::string const &) { state.set(State::PoreAnalysis); })
      .reg({"--blocking-spheres"}, argparser::no_argument,
           "Compute spheres covering the pockets the probe cannot reach, in RASPA .block format "
           "(helium by default, matching the accessible void)",
           [&state](std::string const &) { state.set(State::BlockingSpheres); })
      .reg({"--energy-barrier"}, argparser::no_argument,
           "Compute the lowest energy at which the probe percolates, the energetic counterpart of Df",
           [&state](std::string const &) { state.set(State::PercolationBarrier); })
      .reg({"--brute-force"}, argparser::no_argument,
           "Work the exact geometric properties out again from the atom positions and radii alone, on a grid "
           "and with random points, and report the two side by side",
           [&state](std::string const &) { state.set(State::BruteForce); })
      .reg({"--brute-force-spacing"}, argparser::required_argument,
           "Spacing of the grid the brute-force check floods the void on [Å], default 0.15. What Df and Dif "
           "can resolve is set by this",
           [&](std::string const &arg) { brute_force_spacing = positiveNumber(arg, "--brute-force-spacing"); })
      .reg({"--brute-force-samples"}, argparser::required_argument,
           "Directions thrown at each atom by the brute-force check, default 20000. The surface areas converge "
           "as one over the root of this",
           [&](std::string const &arg) { brute_force_samples = positiveCount(arg, "--brute-force-samples"); })
      .reg({"--brute-force-points"}, argparser::required_argument,
           "Points thrown at the cell by the brute-force check, default 4000000",
           [&](std::string const &arg) { brute_force_points = positiveCount(arg, "--brute-force-points"); })
      .reg({"--brute-force-skip-excluded"}, argparser::no_argument,
           "Leave the convex/saddle/concave decomposition out of the brute-force check, which is the slowest "
           "part of it",
           [&brute_force_skip_excluded](std::string const &) { brute_force_skip_excluded = true; })
      .reg({"--temperature"}, argparser::required_argument,
           "Set the temperature the energy properties are reported against [K]; given, it holds for every "
           "analysis of the run. Omitted, the energy route of --surface-area, --well-surface and --bet take "
           "77.355, the nitrogen experiment's, and every other energy analysis takes 298, also when it is asked "
           "for in the same run as one of those three",
           [&](std::string const &arg)
           {
             temperature = positiveNumber(arg, "--temperature");
             temperature_set = true;
           })
      .reg({"--molecule"}, argparser::required_argument,
           "Use a rigid molecule with a shape of its own, such as CO2, for the energy barrier, the void "
           "fraction, the surface area, the well surface or the BET area",
           [&molecule_name](std::string const &arg) { molecule_name = arg; })
      .reg({"--orientations"}, argparser::required_argument,
           "Number of orientations to average a molecular property over, default 128. An area needs more of "
           "them than a barrier does",
           [&](std::string const &arg) { number_of_orientations = positiveCount(arg, "--orientations"); })
      .reg({"--charges-from"}, argparser::required_argument,
           "Where framework charges come from: 'cif' (default), 'pseudo-atoms', 'charge-equilibration' (EQeq, "
           "with the oxidation states of the force field; --mof gives the metals their charge centres), or "
           "'pacman' / 'pacman-ddec6' / 'pacman-bader' / 'pacman-cm5' / 'pacman-repeat' (PACMAN neural-network "
           "partial charges; see also --pacman-charge-type). A CIF without a charge column leaves every atom "
           "neutral, so a charged guest needs one of the other sources to feel anything",
           [&charges_from](std::string const &arg)
           {
             if (caseInSensStringCompare(arg, "cif") || caseInSensStringCompare(arg, "cif_file"))
               charges_from = CIFReader::UseChargesFrom::CIF_File;
             else if (caseInSensStringCompare(arg, "pseudo-atoms") || caseInSensStringCompare(arg, "pseudoatoms"))
               charges_from = CIFReader::UseChargesFrom::PseudoAtoms;
             else if (caseInSensStringCompare(arg, "charge-equilibration") || caseInSensStringCompare(arg, "eqeq") ||
                      caseInSensStringCompare(arg, "chargeequilibration"))
               charges_from = CIFReader::UseChargesFrom::ChargeEquilibration;
             else if (caseInSensStringCompare(arg, "pacman"))
               charges_from = CIFReader::UseChargesFrom::PACMAN;
             else if (caseInSensStringCompare(arg, "pacman-ddec6") || caseInSensStringCompare(arg, "pacman_ddec6") ||
                      caseInSensStringCompare(arg, "pacman-ddec") || caseInSensStringCompare(arg, "pacman_ddec"))
               charges_from = CIFReader::UseChargesFrom::PACMAN_DDEC6;
             else if (caseInSensStringCompare(arg, "pacman-bader") || caseInSensStringCompare(arg, "pacman_bader"))
               charges_from = CIFReader::UseChargesFrom::PACMAN_Bader;
             else if (caseInSensStringCompare(arg, "pacman-cm5") || caseInSensStringCompare(arg, "pacman_cm5"))
               charges_from = CIFReader::UseChargesFrom::PACMAN_CM5;
             else if (caseInSensStringCompare(arg, "pacman-repeat") || caseInSensStringCompare(arg, "pacman_repeat"))
               charges_from = CIFReader::UseChargesFrom::PACMAN_REPEAT;
             else
               throw std::runtime_error(std::format(
                   "Unknown charge source '{}', expected 'cif', 'pseudo-atoms', 'charge-equilibration', 'pacman', "
                   "'pacman-ddec6', 'pacman-bader', 'pacman-cm5' or 'pacman-repeat'\n",
                   arg));
           })
      .reg({"--pacman-charge-type", "--pacman-model"}, argparser::required_argument,
           "PACMAN partial-charge model to use with '--charges-from pacman': 'ddec6' (default), 'bader', 'cm5' or "
           "'repeat'",
           [&pacman_charge_type](std::string const &arg)
           {
             const auto parsed = CIFReader::pacmanModelFromString(arg);
             if (!parsed.has_value())
             {
               throw std::runtime_error(std::format(
                   "Unknown PACMAN charge model '{}', expected 'ddec6', 'bader', 'cm5' or 'repeat'\n", arg));
             }
             pacman_charge_type = *parsed;
           })
      .reg({"--voronoi"}, argparser::no_argument,
           "Use the Voronoi (radical) pore network for the geometric analyses",
           [&use_voronoi](std::string const &) { use_voronoi = true; })
      .reg({"-apollonius", "--apollonius"}, argparser::no_argument,
           "Use the Apollonius diagram instead of the Voronoi network for the geometric analyses (on its own, "
           "computes the pore analysis)",
           [&use_apollonius](std::string const &) { use_apollonius = true; })
      .reg({"--tessellation"}, argparser::no_argument, "Use tessellation method",
           [&state](std::string const &) { state.set(State::TessellationComputation); })
      .reg({"--zeolite"}, argparser::no_argument, "Use generic zeolite model (TraPPE zeo)",
           [&forceField](std::string const &)
           { forceField = ForceField::makeZeoliteForceField(12.0, true, false, false); })
      .reg({"--mof"}, argparser::no_argument, "Use generic MOF model (TraPPE zeo)",
           [&forceField](std::string const &)
           { forceField = ForceField::makeMetalOrganicFrameworkForceField(12.0, true, false, false); })
      .reg({"--zeo++"}, argparser::no_argument, "Use zeo++ radii",
           [&forceField](std::string const &)
           { forceField = ForceField::makeZeoPlusPlusForceField(12.0, true, false, false); })
      .reg({"--grids"}, argparser::no_argument, "Use grid-based methods",
           [&use_gridbased_methods](std::string const &) { use_gridbased_methods = true; })
      .reg({"--geometric"}, argparser::no_argument,
           "Use geometric methods (the exact Apollonius route unless --monte-carlo, --integration or "
           "--voronoi names another)",
           [&use_geometric_methods](std::string const &) { use_geometric_methods = true; })
      .reg({"--energy"}, argparser::no_argument, "Use energy-based methods",
           [&use_energy_methods](std::string const &) { use_energy_methods = true; })
      .reg({"--monte-carlo"}, argparser::no_argument, "Use Monte Carlo algorithm",
           [&use_monte_carlo_methods](std::string const &) { use_monte_carlo_methods = true; })
      .reg({"--integration"}, argparser::no_argument, "Use integration algorithm",
           [&use_integration_methods](std::string const &) { use_integration_methods = true; })
      .reg({"--128"}, argparser::no_argument, "Use low-accuracy 128x128x128 grid",
           [&gridSize](std::string const &) { gridSize = uint3(128, 128, 128); })
      .reg({"--256"}, argparser::no_argument, "Use medium-accuracy 256x256x256 grid",
           [&gridSize](std::string const &) { gridSize = uint3(256, 256, 256); })
      .reg({"--512"}, argparser::no_argument, "Use high-accuracy 512x512x512 grid",
           [&gridSize](std::string const &) { gridSize = uint3(512, 512, 512); })
      .reg({"--grid-size"}, argparser::required_argument, "Set size of grid: 'X Y Z'",
           [&gridSize](std::string const &arg)
           {
             // three positive integers and nothing else: read as unsigned through a stream, "-64" wrapped to
             // 2^64 - 64, and a zero went on to a division by the grid size
             std::istringstream iss(arg);
             std::array<std::uint32_t, 3> size{};
             std::string word;
             std::size_t count = 0;
             while (iss >> word)
             {
               std::uint32_t value{};
               const auto [end, error] = std::from_chars(word.data(), word.data() + word.size(), value);
               if (count >= 3 || error != std::errc{} || end != word.data() + word.size() || value == 0 ||
                   value > 8192)
               {
                 count = 4;
                 break;
               }
               size[count++] = value;
             }
             if (count != 3)
             {
               throw std::runtime_error("Invalid --grid-size: expected three positive integers (at most 8192) "
                                        "separated by spaces wrapped in quotation marks");
             }
             gridSize = uint3(size[0], size[1], size[2]);
           })
      .reg({"--minimum-range"},
           argparser::required_argument,
           "Minimum range", 
           [&](std::string const &arg) { minimum_range = finiteNumber(arg, "--minimum-range"); })
      .reg({"--maximum-range"},
           argparser::required_argument,
           "Maximum range", 
           [&](std::string const &arg) { maximum_range = positiveNumber(arg, "--maximum-range"); })
      .reg({"--probe", "--probe-atom-name"},
           argparser::required_argument,
           "Spherical surface / occupancy probe label (e.g. Ar → probe-Ar in the force field, or the "
           "ephemeral name when --probe-size-parameter / --probe-strength-parameter are set). "
           "Does not change helium accessibility labelling",
           [&probe_atom_name](std::string const &arg) { probe_atom_name = arg; })
      .reg({"--probe-size-parameter"},
           argparser::required_argument,
           "σ of an ephemeral spherical uncharged LJ probe [Å] (e.g. 3.31). Does not modify the force "
           "field; overrides --probe defaults when both are given. Helium still labels reachable vs sealed",
           [&](std::string const &arg) { probe_size = positiveNumber(arg, "--probe-size-parameter"); })
      .reg({"--probe-strength-parameter"},
           argparser::required_argument,
           "ε/k of an ephemeral spherical uncharged LJ probe [K] (e.g. 36.0). Does not modify the force field",
           [&](std::string const &arg) { probe_strength = nonNegativeNumber(arg, "--probe-strength-parameter"); })
      .reg({"--use-well-depth-as-size"},
           argparser::no_argument,
           "Uses the well-depth location (1.1225 times sigma) as the size of the atom", 
           [&well_depth_factor](std::string const &) { well_depth_factor = std::pow(2.0, 1.0 / 6.0); })
      .reg({"--iso-value"},
           argparser::required_argument,
           "Sets the isovalue for the iso-surface energy surfaces, in Kelvin",
           // (in Kelvin, as every energy the program takes: the number was handed on as it was, in the internal
           // unit of 10 J/mol, 1.2 K to the unit)
           [&](std::string const &arg) { iso_value = finiteNumber(arg, "--iso-value") * Units::KelvinToEnergy; })
      .reg({"--blocking-threshold"},
           argparser::required_argument,
           "How many kT a region must cost a molecule to leave before the energy route blocks it (default 30, "
           "which holds it about ten seconds at a lattice frequency of 1e12 per second)",
           [&](std::string const &arg) { blocking_threshold = positiveNumber(arg, "--blocking-threshold"); })
      .reg({"--number-of-slices"}, argparser::required_argument,
           "Set number of slices: of the energy integration, or of each smooth piece of the exact surface area",
           [&](std::string const &arg) { number_of_slices = positiveCount(arg, "--number-of-slices"); })
      .reg({"--number-of-bins"}, argparser::required_argument,
           "Set the number of pore sizes the pore-size distribution is evaluated at",
           [&](std::string const &arg) { number_of_bins = positiveCount(arg, "--number-of-bins"); })
      .reg({"-e", "--energy-grid-computation"}, argparser::required_argument,
           "Compute Energy grid for given list of pseudo atoms",
           [&state, &pseudoAtomsGrid](std::string const &arg)
           {
             state.set(State::EnergyGrid);
             // non-negative integers and nothing else: read as unsigned through a stream, '-1' wrapped to 2^64 - 1, and
             // the first word that was not a number ended the list silently
             std::istringstream iss(arg);
             std::string word;
             while (iss >> word)
             {
               std::size_t idx{};
               const auto [end, error] = std::from_chars(word.data(), word.data() + word.size(), idx);
               if (error != std::errc{} || end != word.data() + word.size())
               {
                 throw std::runtime_error(std::format(
                     "Invalid Energy Grid Computation: '{}' is not a pseudo-atom index; list them with '0 1 2 ...'",
                     word));
               }
               pseudoAtomsGrid.push_back(idx);
             }
             if (pseudoAtomsGrid.empty())
             {
               throw std::runtime_error("Invalid Energy Grid Computation, list pseudo atom indices with '0 1 2 ...'");
             }
           })
      .reg({"--tricubic"}, argparser::no_argument, "Set interpolation scheme to tricubic",
           [&order](std::string const &) { order = ForceFieldSettings::InterpolationScheme::Tricubic; })
      .reg({"--triquintic"}, argparser::no_argument, "Set interpolation scheme to triquintic",
           [&order](std::string const &) { order = ForceFieldSettings::InterpolationScheme::Triquintic; })
      .reg({"--Lennard-Jones"}, argparser::no_argument, "Set interpolation energy grid to Lennard-Jones",
           [&gridType](std::string const &) { gridType = ForceFieldSettings::InterpolationGridType::LennardJones; })
      .reg({"--Ewald"}, argparser::no_argument, "Set interpolation energy grid to Ewald",
           [&gridType](std::string const &) { gridType = ForceFieldSettings::InterpolationGridType::EwaldReal; })
      .reg({"--from-lammps"}, argparser::required_argument,
           "Convert a LAMMPS 'read_data' file to RASPA input (force_field.json, component JSON files, "
           "simulation.json) and exit. Combine with --lammps-input for the styles and --output-dir",
           [&from_lammps_data](std::string const &arg) { from_lammps_data = arg; })
      .reg({"--lammps-input"}, argparser::required_argument,
           "LAMMPS input script that defines bond/angle/dihedral/pair styles, special_bonds and pair_modify for "
           "--from-lammps (without it harmonic/harmonic/nharmonic/lj-cut are assumed)",
           [&from_lammps_input](std::string const &arg) { from_lammps_input = arg; })
      .reg({"--from-prmtop"}, argparser::required_argument,
           "Convert an AMBER 'prmtop' topology to RASPA input (force_field.json, component JSON files, "
           "simulation.json, restart.json) and exit. Combine with --inpcrd for the coordinates and --output-dir; "
           "water (WAT/HOH/TIP3) becomes a rigid component",
           [&from_prmtop](std::string const &arg) { from_prmtop = arg; })
      .reg({"--inpcrd"}, argparser::required_argument,
           "AMBER ASCII coordinate file (inpcrd / rst7) for --from-prmtop; its positions and box seed the RASPA "
           "configuration through restart.json",
           [&prmtop_coordinates](std::string const &arg) { prmtop_coordinates = arg; })
      .reg({"--cutoff"}, argparser::required_argument,
           "Van der Waals / real-space Coulomb cut-off in Angstrom written by --from-prmtop (default 10)",
           [&](std::string const &arg) { prmtop_cutoff = positiveNumber(arg, "--cutoff"); })
      .reg({"--truncation"}, argparser::required_argument,
           "Van der Waals truncation written by --from-prmtop: truncated (default), shifted, switched (the OpenMM "
           "switching function), or force-switched (CHARMM vfswitch)",
           [&prmtop_truncation](std::string const &arg) { prmtop_truncation = arg; })
      .reg({"--switching-distance"}, argparser::required_argument,
           "Where the switching of --truncation switched / force-switched starts, in Angstrom (default: 2 below "
           "the cut-off)",
           [&](std::string const &arg) { prmtop_switching_distance = positiveNumber(arg, "--switching-distance"); })
      .reg({"--output-dir"}, argparser::required_argument,
           "Directory for the files written by --from-lammps or --from-prmtop (default 'raspa-from-lammps' / "
           "'raspa-from-prmtop')",
           [&conversion_output](std::string const &arg) { conversion_output = arg; })
      .reg({"--cpu"}, argparser::no_argument, "Compute on the cpu (the default, unless --gpu is given)",
           [&use_cpu](std::string const &) { use_cpu = true; })
      .reg({"--gpu"}, argparser::no_argument, "Compute on the gpu", [&use_gpu](std::string const &) { use_gpu = true; })
      // register positional arguments
      .pos("INPUT_CIF_FILE",        // will be used in help to illustrate the argument
           "Set CIF file to read",  // will be displayed in help
           [&input_files](std::string const &arg) { input_files = arg; });

  try
  {
    // parse command-line and execute handlers accordingly
    opt();
  }
  // user requested help, help was shown,
  // everything's fine, so exit smoothly
  catch (::argparser::help_requested_exception const &)
  {
    std::exit(0);
  }
  // handle cases where a required argument was not given
  catch (::argparser::argument_required_exception const &e)
  {
    std::cerr << "\u001b[31;1mERROR: " << e.what() << "\u001b[0m\n";
    std::exit(-1);
  }
  // handle cases where an unknown switch was given
  catch (::argparser::unknown_option_exception const &e)
  {
    std::cerr << "\u001b[31;1mERROR: " << e.what() << "\u001b[0m\n";
    // display_help ends by throwing help_requested_exception: thrown from this handler it escaped the try and
    // terminated the program
    try
    {
      opt.display_help();
    }
    catch (::argparser::help_requested_exception const&)
    {
    }
    std::exit(-2);
  }
  // handle all other exceptions
  catch (std::exception const &e)
  {
    std::cerr << "\u001b[31;1mERROR: " << e.what() << "\u001b[0m\n";
    std::exit(-3);
  }

  if (from_lammps_data)
  {
    if (conversion_output) from_lammps_output = *conversion_output;
    try
    {
      std::optional<std::filesystem::path> inputScript{};
      if (from_lammps_input) inputScript = std::filesystem::path(*from_lammps_input);
      LAMMPS::ReadResult converted = LAMMPS::readDataFile(std::filesystem::path(*from_lammps_data), inputScript);
      LAMMPS::writeRaspaInput(converted, std::filesystem::path(from_lammps_output));
      std::cout << std::format("Converted '{}': {} atoms, {} component template(s) -> '{}'\n", *from_lammps_data,
                               converted.positions.size(), converted.components.size(), from_lammps_output);
      for (const LAMMPS::ReadComponent &component : converted.components)
        std::cout << std::format("  {:<12} {} atoms x {} molecules\n", component.name, component.atomsPerMolecule,
                                 component.count);
      for (const std::string &warning : converted.warnings) std::cout << "  " << warning << '\n';
    }
    catch (std::exception const &e)
    {
      std::cerr << "\u001b[31;1mERROR: " << e.what() << "\u001b[0m\n";
      std::exit(-4);
    }
    std::exit(0);
  }

  if (from_prmtop)
  {
    std::string outputDirectory = conversion_output.value_or("raspa-from-prmtop");
    try
    {
      std::optional<std::filesystem::path> coordinateFile{};
      if (prmtop_coordinates) coordinateFile = std::filesystem::path(*prmtop_coordinates);
      AMBER::ReadOptions options{};
      if (prmtop_cutoff) options.cutOff = *prmtop_cutoff;
      if (prmtop_truncation) options.truncationMethod = *prmtop_truncation;
      if (prmtop_switching_distance) options.switchingDistance = *prmtop_switching_distance;
      // the converted input's 'ExternalTemperature' (the reader keeps its own default when none is given)
      if (temperature_set) options.temperature = temperature;
      AMBER::ReadResult converted =
          AMBER::readPrmtop(std::filesystem::path(*from_prmtop), coordinateFile, options);
      AMBER::writeRaspaInput(converted, std::filesystem::path(outputDirectory));
      std::cout << std::format("Converted '{}': {} component(s){} -> '{}'\n", *from_prmtop,
                               converted.components.size(),
                               converted.positions.empty() ? "" : std::format(", {} atoms", converted.positions.size()),
                               outputDirectory);
      for (const AMBER::ReadComponent &component : converted.components)
        std::cout << std::format("  {:<14} {} atoms x {} molecules ({})\n", component.name, component.atomsPerMolecule,
                                 component.count, component.rigid ? "rigid" : "flexible");
      for (const std::string &warning : converted.warnings) std::cout << "  " << warning << '\n';
    }
    catch (std::exception const &e)
    {
      std::cerr << "\u001b[31;1mERROR: " << e.what() << "\u001b[0m\n";
      std::exit(-4);
    }
    std::exit(0);
  }

  // The surface areas answer for the nitrogen experiment, so with no temperature given they default to its
  // boiling point rather than to room temperature. It matters: at 298 K the orientational free energy pays
  // an entropy toll in the tight channels that the 77 K measurement never pays, and the sheet reads a tenth
  // small for a reason that has nothing to do with the geometry.
  // That default is of the three routes that measure such a surface, the energy route of --surface-area,
  // --well-surface and --bet, and it is handed to those alone. Written over the one temperature of the run, it
  // was the temperature of every other energy analysis asked for beside a surface area as well, a geometric
  // one included: the Boltzmann average and the Henry coefficient of the void fraction, the pore volume, the
  // depth in kT at which a region is blocked and the barrier in kT were then those of 77 K, where on their own
  // they are those of 298 K. A temperature that is given holds for every analysis.
  const double surfaceTemperature = temperature_set ? temperature : nitrogenBETTemperature;

  if (!use_cpu && !use_gpu) use_cpu = true;

  std::vector<BlockingSphere> analysis_blocking;
  double blocking_ramp = 0.0;
  double blocking_ceiling = 0.0;

  // The energy-based properties are the same arithmetic on a field whichever machine filled the field in, so
  // the backend is chosen once here and handed down. Asking for the other one changes nothing but the
  // precision of the field and the time it takes to build. Blocking spheres, when they have been computed for
  // this structure, are written onto every energy field the backend returns.
  // The same spheres for a route that builds its field itself and so does not go through the backend.
  auto blockedPockets = [&]() -> std::span<const BlockingSphere>
  {
    if (!apply_blocking) return {};
    return analysis_blocking;
  };

  // The field as the force field gives it, with nothing written onto it. The energy route to the blocking
  // spheres reads this one: what it is asked for is every region too deep to leave, and on a field that already
  // has the geometric spheres written onto it the cages those cover are solid, hold no cavity, and were left
  // out of the file the route wrote.
  auto unblockedEnergyBackend = [&] { return use_gpu ? openCLEnergyBackend() : cpuEnergyBackend(); };

  auto energyBackend = [&](bool surface = false)
  {
    EnergyBackend backend = unblockedEnergyBackend();
    if (apply_blocking && !analysis_blocking.empty())
    {
      backend = withBlockedPockets(backend, analysis_blocking, surface ? blocking_ramp : 0.0, blocking_ceiling,
                                   surface ? iso_value : 0.0);
    }
    return backend;
  };

  // Serial unless threads were asked for. An analysis that can use them looks the pool up and finds it empty
  // otherwise, and takes the route it has always taken; see `exact_parallel` for what the threaded routes are
  // and are not promised to agree with.
  ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance().init(
      num_threads, num_threads > 1 ? ThreadPool::ThreadingType::ThreadPool : ThreadPool::ThreadingType::Serial);

  // --geometric on its own means the exact answer: the Apollonius route measures the areas and the void
  // rather than sampling them. Unless a sampled (--monte-carlo) or sliced (--integration) estimate is
  // asked for by name, or the Voronoi network is named instead, the geometric analyses take that route.
  if (use_geometric_methods && !use_monte_carlo_methods && !use_integration_methods && !use_voronoi)
  {
    use_apollonius = true;
  }

  // The grid-based methods run on the device grid: --grids alone, without --gpu and without another route, printed
  // the headers of what was asked for, ran none of it and exited as if it had succeeded.
  if (use_gridbased_methods && !use_gpu && !use_apollonius && !use_voronoi && !use_geometric_methods &&
      !use_monte_carlo_methods && !use_integration_methods && !use_energy_methods)
  {
    std::cerr << "\u001b[31;1mERROR: --grids runs on the device grid: add --gpu (or choose another route)"
                 "\u001b[0m\n";
    std::exit(-1);
  }

  // A pore-size distribution asked for without a route takes the exact one (it ran nothing at all otherwise).
  const bool poreSizeDistribution = state.test(State::PSD) || state.test(State::PSDPeaks);
  if (poreSizeDistribution && !use_gridbased_methods && !use_apollonius && !use_voronoi && !use_monte_carlo_methods &&
      !use_energy_methods)
  {
    use_apollonius = true;
  }

  // A surface area or void fraction asked for without a route takes the exact one as well (it printed a header and
  // ran nothing).
  if ((state.test(State::SurfaceArea) || state.test(State::VoidFraction)) && !use_gridbased_methods &&
      !use_apollonius && !use_voronoi && !use_geometric_methods && !use_monte_carlo_methods &&
      !use_integration_methods && !use_energy_methods)
  {
    use_apollonius = true;
  }

  // A pore network is only of use to an analysis that reads one, so asking for the Apollonius diagram
  // without saying what to do with it is asking for the pore analysis; the pore-size distributions read it too.
  if ((use_apollonius || use_voronoi) && !state.test(State::SurfaceArea) && !state.test(State::VoidFraction) &&
      !state.test(State::BlockingSpheres) && !poreSizeDistribution && !state.test(State::PSD_BV))
  {
    state.set(State::PoreAnalysis);
  }

  // The Ban-Vlugt pore-size distribution runs on the device grid only, and the tessellation from the device clearance
  // grid or from the energy: asked for otherwise they printed their header, ran nothing and exited as if they had
  // succeeded.
  if (state.test(State::PSD_BV) && !(use_gridbased_methods && use_gpu))
  {
    std::cerr << "\u001b[31;1mERROR: --pore-size-distribution-ban-vlugt runs on the device grid only: add --grids --gpu"
                 "\u001b[0m\n";
    std::exit(-1);
  }
  if (state.test(State::TessellationComputation) && !(use_gridbased_methods && use_gpu) && !use_energy_methods)
  {
    std::cerr << "\u001b[31;1mERROR: --tessellation needs --grids --gpu (the geometric tessellation of the device "
                 "clearance grid) or --energy (the energy tessellation)\u001b[0m\n";
    std::exit(-1);
  }

  // A void fraction has no sliced route: --integration alone holds back the exact route it would otherwise take, so
  // that the header was printed, nothing was computed and the program exited as if it had succeeded.
  if (state.test(State::VoidFraction) && use_integration_methods && !(use_gridbased_methods && use_gpu) &&
      !use_apollonius && !use_voronoi && !use_monte_carlo_methods && !use_energy_methods)
  {
    std::cerr << "\u001b[31;1mERROR: --void-fraction has no --integration route: leave it out for the exact void "
                 "fraction, or choose --monte-carlo, --energy, --voronoi or --grids --gpu\u001b[0m\n";
    std::exit(-1);
  }
  // The Widom insertions of the energy void fraction are those of a single spherical probe (the one of --probe,
  // helium where none is given). --molecule was read and not used there: the insertions of the probe were
  // reported, without a name, for the molecule that was asked for.
  if (state.test(State::VoidFraction) && use_energy_methods && use_monte_carlo_methods && molecule_name.has_value())
  {
    std::cerr << "\u001b[31;1mERROR: --void-fraction --energy --monte-carlo inserts a single spherical probe (the "
                 "one of --probe, helium by default): leave out --molecule, or leave out --monte-carlo for the void "
                 "fraction of the molecule from the energy grid\u001b[0m\n";
    std::exit(-1);
  }

  if (pacman_charge_type.has_value())
  {
    if (!CIFReader::isPACMAN(charges_from))
    {
      throw std::runtime_error("--pacman-charge-type requires '--charges-from pacman'\n");
    }
    if (charges_from == CIFReader::UseChargesFrom::PACMAN)
    {
      charges_from = *pacman_charge_type;
    }
    else if (charges_from != *pacman_charge_type)
    {
      throw std::runtime_error(std::format("Conflicting '--charges-from' ('{}') and '--pacman-charge-type'\n",
                                           CIFReader::useChargesFromName(charges_from)));
    }
  }

  // No analysis asked for: the structure was read and the program exited as if something had been computed.
  if (state.none())
  {
    std::cerr << "\u001b[31;1mERROR: no analysis asked for (see --help)\u001b[0m\n";
    std::exit(-1);
  }
  // (the distributions start at zero: the option was read and never used)
  if (minimum_range.has_value())
  {
    std::cerr << "WARNING: --minimum-range is not used: the pore-size distributions start at zero\n";
  }

  // start running
  // the one positional argument, as given: split on spaces, a path with a space in it was taken for two files, and an
  // empty one for none, so the analyses asked for ran on nothing and the program exited as if it had succeeded
  if (input_files.empty())
  {
    std::cerr << "\u001b[31;1mERROR: no input CIF file given\u001b[0m\n";
    std::exit(-1);
  }
  const std::vector<std::string> filenames{input_files};
  // a force field chosen on the command line holds for every file; one detected from a file holds for that file
  const std::optional<ForceField> selectedForceField = forceField;
  for (const std::string &filename : filenames)
  {
    std::cout << "computing structure " << filename << std::endl;

    std::filesystem::path frameworkPathfile = std::filesystem::path(filename);
    if (!std::filesystem::exists(frameworkPathfile))
    {
      throw std::runtime_error(std::format("File '{}' not found\n", filename));
    }

    std::string stem = std::filesystem::path(filename).stem().string();

    // the file as given, directory and extension included (the stem alone was looked up in the working directory
    // and in RASPA_DIR, which could be another file of the same name)
    const std::string file_content = readFileContent(filename, "");

    // reads the CIF with 'candidate' into 'framework', or says why it could not
    auto readWith = [&](const ForceField& candidate) -> std::optional<CIFReader::ParseError>
    {
      const auto cif = CIFReader::readCIFString(file_content, candidate, charges_from);
      if (!cif.has_value()) return cif.error();
      auto [simulation_box, space_group_hall_symbol, defined_atoms, fractional_atoms_unit_cell] = cif.value();
      framework = Framework(candidate, stem, simulation_box, space_group_hall_symbol, defined_atoms,
                            fractional_atoms_unit_cell, {1, 1, 1});
      return std::nullopt;
    };
    auto invalidInput = [&]()
    { return std::runtime_error(std::format("'{}' could not be read as a CIF file\n", filename)); };
    // A site with an occupancy below one is said as that. It was the error that is left when the file is not
    // invalid, "the atom types are not in the force field", and in the search for a force field every candidate
    // was tried and none found for a file whose atom types are all in the first.
    auto partialOccupancy = [&]()
    {
      return std::runtime_error(std::format(
          "'{}' has sites with a partial occupancy: a disordered model, which names no one structure; give a file "
          "with every site fully occupied\n",
          filename));
    };

    forceField = selectedForceField;
    if (forceField.has_value())
    {
      if (const auto error = readWith(forceField.value()); error.has_value())
      {
        if (error.value() == CIFReader::ParseError::invalidInput) throw invalidInput();
        if (error.value() == CIFReader::ParseError::partialOccupancy) throw partialOccupancy();
        throw std::runtime_error(std::format("The atom types of '{}' are not in the selected force field\n", filename));
      }
    }
    else
    {
      // auto-detect: the zeolite force field first, then the general MOF force field
      for (ForceField candidate : {ForceField::makeZeoliteForceField(12.0, true, false, false),
                                   ForceField::makeMetalOrganicFrameworkForceField(12.0, true, false, false)})
      {
        const auto error = readWith(candidate);
        if (!error.has_value())
        {
          forceField = std::move(candidate);
          break;
        }
        if (error.value() == CIFReader::ParseError::invalidInput) throw invalidInput();
        if (error.value() == CIFReader::ParseError::partialOccupancy) throw partialOccupancy();
      }
    }

    if (!forceField.has_value())
    {
      throw std::runtime_error(
          std::format("Could not assign a force field to '{}'. The atom types in the CIF are not in the "
                      "zeolite or MOF force field.\n",
                      filename));
    }

    // Custom σ/ε define an ephemeral analysis probe on PairInteractions below — not a force-field type.
    // --probe only supplies the label (and default ε/σ from a small alias table when one side is omitted).

    // The structural analysis is a library of its own, built on the same foundations as the simulation
    // engine rather than on the engine, so it is handed neither a framework nor a force field. This is where
    // the two become what it does take: a cell with a set of typed and charged atom centres in it, and a
    // table of what a pair of types does to one another. Ephemeral probe σ/ε are applied to the
    // interactions table below, not to the force field.
    Crystal crystal = StructureInput::makeCrystal(framework);
    PairInteractions interactions = StructureInput::makeInteractions(forceField.value());

    ephemeral_probe_type.reset();

    auto stripProbePrefix = [](std::string name) -> std::string
    {
      if (name.starts_with("probe-")) return name.substr(6);
      return name;
    };

    // Analysis-probe aliases (ε/k in K, σ in Å). Used only to fill a missing size or strength when
    // building an ephemeral probe; a bare --probe Ar still selects probe-Ar from the force field.
    auto probeAlias = [](std::string key) -> std::optional<std::pair<double, double>>
    {
      if (key.starts_with("probe-")) key = key.substr(6);
      for (char &c : key) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      if (key == "he") return std::pair{10.9, 2.64};
      if (key == "ar") return std::pair{124.070, 3.38};
      if (key == "ch4") return std::pair{158.5, 3.72};
      if (key == "n2") return std::pair{36.0, 3.31};
      return std::nullopt;
    };

    if (probe_size.has_value() || probe_strength.has_value())
    {
      std::string label = probe_atom_name.has_value() ? stripProbePrefix(probe_atom_name.value()) : "custom";
      if (label.empty()) label = "custom";

      double sigma = probe_size.value_or(0.0);
      double epsilonKelvin = probe_strength.value_or(0.0);
      // The form of the pair that a size or a strength of the probe is taken from, where that is not the
      // Lennard-Jones pair: the probe that is entered is then of that form as well, and no 12-6 probe with the
      // numbers of another potential.
      std::string formOfTheProbe{};
      if (!probe_size.has_value() || !probe_strength.has_value())
      {
        // The probe of that name in the force field in hand comes before the table: the force fields do not
        // agree on every probe (nitrogen is 36 K and 3.31 A for the zeolites, 91.5 K and 3.681 A for the
        // others), and a size given for the probe of one of them was paired with the strength of another's.
        std::optional<std::pair<double, double>> alias{};
        if (probe_atom_name.has_value())
        {
          const std::string given = probe_atom_name.value();
          std::optional<std::size_t> known = interactions.findType(given);
          if (!known.has_value() && !given.starts_with("probe-")) known = interactions.findType("probe-" + given);
          if (known.has_value())
          {
            const PairParameters &self = interactions[known.value()];
            // (a size that is asked for is refused of a form that has none)
            alias = std::pair{self.strengthParameter * Units::EnergyToKelvin,
                              probe_size.has_value() ? self.sizeParameter : 2.0 * interactions.radius(known.value())};
            if (!interactions.otherForms.empty())
            {
              formOfTheProbe = interactions.otherForms[known.value() * interactions.numberOfTypes + known.value()];
            }
          }
          else
          {
            alias = probeAlias(given);
          }
        }
        if (!alias.has_value())
        {
          throw std::runtime_error(
              "Ephemeral probe: both --probe-size-parameter and --probe-strength-parameter are required "
              "unless --probe names a known alias (He, Ar, CH4, N2)\n");
        }
        if (!probe_strength.has_value()) epsilonKelvin = alias->first;
        if (!probe_size.has_value()) sigma = alias->second;
      }

      // The probe is entered in the table under the name it was given, because the name a route is handed is
      // both how it finds the probe and what it calls it in its report and in the name of its file. Entered
      // under a name of its own and relabelled afterwards, it was relabelled only on the routes that had been
      // taught to, and the rest reported a probe called "custom"; and the relabelling was by whether there was
      // an ephemeral probe and not by whether it was the one in hand, so a route that had been given helium
      // wrote helium's numbers under this one's name.
      //
      // A name the table already has is something else's, a framework atom's or one of the force field's own
      // probes, and adding a probe under it would overwrite that row, so a name that is taken is told apart.
      std::string typeName = label;
      while (interactions.findType(typeName).has_value()) typeName += "-custom";
      interactions.addSphericalProbe(typeName, epsilonKelvin * Units::KelvinToEnergy, sigma, formOfTheProbe);
      ephemeral_probe_type = typeName;
    }

    // The probe the geometric analyses sample with. Not every force field defines every probe, a
    // custom one read from a file need define none of them, so an unchosen default falls back to
    // nitrogen rather than aborting the run over a name the user never asked for. A probe named on
    // the command line overrides the surface / occupancy probe, but never the helium accessibility
    // label: reachable vs sealed is always He. An ephemeral σ/ε probe is the type it was entered as.
    auto geometricProbe = [&](const std::string& preferred) -> std::string
    {
      // a probe asked for (--probe, --probe-size-parameter / --probe-strength-parameter) comes before the default
      // of the route ('probe-He' for the void fraction)
      if (ephemeral_probe_type.has_value()) return ephemeral_probe_type.value();
      if (probe_atom_name.has_value())
      {
        std::string name = probe_atom_name.value();
        if (interactions.findType(name).has_value()) return name;
        if (!name.starts_with("probe-"))
        {
          std::string prefixed = "probe-" + name;
          if (interactions.findType(prefixed).has_value()) return prefixed;
        }
        return name.starts_with("probe-") ? name : "probe-" + name;
      }
      if (forceField->findPseudoAtom(preferred).has_value()) return preferred;
      return "probe-N2";
    };

    // The probe that labels a surface reachable or sealed, which is helium whatever the surface is measured
    // with: `geometricProbe` hands back the probe asked for, and asked for helium's place it handed that one
    // back as well, so naming a surface probe took the helium labelling away with it. A surface probe smaller
    // than helium reaches everything helium does and more, and is then its own label; so is any probe of a
    // force field that has no helium.
    auto reachabilityProbe = [&](const std::string &surfaceProbe) -> std::string
    {
      std::optional<std::size_t> helium = interactions.findType("probe-He");
      std::optional<std::size_t> surface = interactions.findType(surfaceProbe);
      if (!helium.has_value() || !surface.has_value()) return surfaceProbe;
      if (interactions.radius(helium.value()) > interactions.radius(surface.value()))
      {
        return surfaceProbe;
      }
      return "probe-He";
    };

    // The molecule the energy routes answer for. A name given with --molecule is looked for among the ones
    // with a shape of their own first and among the pseudo-atoms after, so that a single site can be sent
    // the long way round and held against the direct route; with no name it is the probe atom, as one site.
    auto energyMolecule = [&](const std::string &what, const std::string &preferred) -> LinearProbe
    {
      if (!molecule_name.has_value() && ephemeral_probe_type.has_value())
      {
        std::optional<LinearProbe> probe = LinearProbe::singleSite(interactions, ephemeral_probe_type.value());
        if (!probe.has_value())
        {
          throw std::runtime_error(std::format("Unknown ephemeral probe '{}' for the {}\n",
                                               ephemeral_probe_type.value(), what));
        }
        return probe.value();
      }

      // Only a name given with --molecule is looked for among the molecules with a shape. The name of the probe
      // was looked for there as well: '--probe N2' (or CO2, O2, H2, NO) with a force field that has both the
      // single pseudo-atom of that name and the atoms of the molecule was answered with the charged molecule of
      // several sites, evaluated in one fixed orientation, where the one site was asked for.
      if (molecule_name.has_value())
      {
        std::optional<LinearProbe> molecule = LinearProbe::named(interactions, molecule_name.value());
        if (!molecule.has_value()) molecule = LinearProbe::singleSite(interactions, molecule_name.value());
        if (!molecule.has_value())
        {
          throw std::runtime_error(std::format("Unknown molecule '{}' for the {}\n", molecule_name.value(), what));
        }
        return molecule.value();
      }

      const std::string name = geometricProbe(preferred);
      std::optional<LinearProbe> probe = LinearProbe::singleSite(interactions, name);
      if (!probe.has_value())
      {
        throw std::runtime_error(std::format("Unknown probe atom '{}' for the {}\n", name, what));
      }
      return probe.value();
    };

    // A molecule with a shape has to be averaged over its orientations; a single site has only the one. It is
    // the molecule in hand that says which it is, not whether it was named with --molecule: the two differed
    // for a probe that was answered with a molecule of several sites, which then had the single orientation.
    auto energyOrientations = [&](const LinearProbe &molecule)
    { return molecule.sites.size() > 1 ? number_of_orientations : std::size_t{1}; };

    // Whether the single site a route is about to probe with carries a charge. The routes that take the probe
    // by its name build a field of the van der Waals interaction alone: for an ion (Na+, Cl-) they left the
    // electrostatics out without a word, where the routes that take it as a molecule of one site include it
    // on the processor and on the device alike. A charged probe is therefore sent round as that molecule.
    auto probeIsCharged = [&](const std::string &probe) -> bool
    {
      const std::optional<std::size_t> type = interactions.findType(probe);
      return type.has_value() && type.value() < interactions.charges.size() &&
             interactions.charges[type.value()] != 0.0;
    };

    // What the geometric routes read their sizes from. With --use-well-depth-as-size an atom is as large as the
    // distance at which its well is deepest, 2^(1/6) σ, and that holds for every route that measures the
    // structure as hard spheres: the diagrams, the grids and the brute-force check as much as the sampled
    // routes, which scale their own radii further down. A mixed size is a mean of two sizes, so scaling the
    // table scales the contact distance of every pair and with it every radius these routes derive. The
    // energy routes are not handed this table: an energy is of the sizes the force field has.
    const PairInteractions geometry =
        well_depth_factor == 1.0 ? interactions : interactions.withSizesScaledBy(well_depth_factor);
    if (well_depth_factor != 1.0)
    {
      std::cout << "Atom sizes for the geometric routes are taken at the well depth, " << well_depth_factor
                << " times sigma" << std::endl;
    }

    analysis_blocking.clear();
    forgetMolecularField();
    // Whether an energy route of this run reads the blocked pockets, which is every use below of 'energyBackend',
    // of 'blockedPockets' and of the spheres themselves. --energy alone does not say so: the energy route to the
    // blocking spheres reads the field without them ('unblockedEnergyBackend'), the energy pore-size
    // distribution skips --psd-peaks, and the Ban-Vlugt distribution, the brute-force check and the grids of -e
    // have no energy route. For --energy with only those the spheres were computed all the same and announced
    // as applied to a landscape that nothing read.
    const bool energyRouteReadsBlocking =
        (use_energy_methods &&
         (state.test(State::TessellationComputation) || state.test(State::SurfaceArea) ||
          state.test(State::VoidFraction) || (state.test(State::PSD) && !state.test(State::PSDPeaks)) ||
          state.test(State::PoreAnalysis))) ||
        // (these are energy routes without --energy; the percolation barrier is one as well: without it here its
        // blocking was never computed)
        state.test(State::WellSurface) || state.test(State::BET) || state.test(State::PercolationBarrier);
    const bool wants_energy_blocking = apply_blocking && energyRouteReadsBlocking;
    if (wants_energy_blocking)
    {
      // helium, as the surface-area route labels with it: a cage a hard sphere the size of the adsorbate cannot
      // enter is not thereby one the adsorbate cannot enter at this temperature
      std::string blockingProbe = reachabilityProbe(geometricProbe("probe-N2"));
      // (from the sizes the geometric routes read: the spheres are the surface-area route's, and with
      // --use-well-depth-as-size that route measures the atoms at the well depth, so spheres taken from the
      // force field's own sizes blocked other pockets than the ones the area beside them called sealed)
      analysis_blocking = analysisBlockingSpheres(geometry, crystal, blockingProbe);
      blocking_ramp = blockedEnergyPerAngstromInKelvin * Units::KelvinToEnergy;
      blocking_ceiling = probeEnergyCeilingInKelvin * Units::KelvinToEnergy;
      if (!analysis_blocking.empty())
      {
        // (said of the routes that read them: the energy route to the blocking spheres, when it is asked for
        // beside one, is not among them)
        std::cout << analysis_blocking.size() << " blocking spheres from the exact surface-area route, applied to "
                  << "the energy landscape"
                  << (state.test(State::BlockingSpheres) && use_energy_methods
                          ? " (not to the one --blocking-spheres --energy reads)"
                          : "")
                  << std::endl;
      }
    }

    // The sampling routines go further still and ask for no types at all, only a cell, a set of atom centres
    // and the radius of each atom's contact sphere. This is where the mixing rule becomes those radii, once
    // and in one place rather than repeated in each of them.
    auto sampledStructure = [&](std::vector<double> radii) -> SampledStructure
    {
      return SampledStructure{.name = crystal.name,
                              .spaceGroupHallNumber = crystal.spaceGroupHallNumber,
                              .unitCell = crystal.unitCell,
                              .positions = crystal.cartesianPositions(),
                              .radii = std::move(radii),
                              .mass = crystal.mass};
    };

    // The distance at which a probe is in contact with an atom, for the routes that sample hard spheres. It is
    // the mixed size of the pair; but an ephemeral probe is entered with no size against a type it has no
    // strength with (the energy routes read a size there as a wall), which is every type for a probe given
    // no strength at all and any site of no strength for the others. As a hard sphere such a pair is still
    // the two radii apart, which is what the diagram routes make of it, and without this the sampled routes
    // took the atom for a point and reported no surface and a cell that was all void.
    auto contactDistance = [&](std::size_t probeType, std::size_t atomType) -> double
    {
      const double mixed = interactions(probeType, atomType).sizeParameter;
      if (mixed > 0.0) return mixed;
      // (the two radii, refused for a type whose own interaction is of a form without a size)
      return interactions.radius(probeType) + interactions.radius(atomType);
    };

    // For the routines that measure the wall: a point is in contact when the probe's centre is a mixed
    // diameter from the atom's, so that is the radius of each atom's sphere. An unknown probe is refused
    // here rather than after the structure has been assembled.
    auto sampledSurface = [&](const std::string &probeName) -> std::pair<SampledStructure, SampledProbe>
    {
      std::optional<std::size_t> probeType = interactions.findType(probeName);
      if (!probeType.has_value())
      {
        throw std::runtime_error(std::format("Unknown probe atom '{}' for the surface area\n", probeName));
      }

      std::vector<double> radii;
      radii.reserve(crystal.size());
      for (const CrystalAtom &atom : crystal.atoms)
      {
        radii.push_back(well_depth_factor * contactDistance(probeType.value(), atom.type));
      }

      SampledProbe probe{.name = probeName,
                         .sizeParameter = 2.0 * interactions.radius(probeType.value()),
                         .wellDepthFactor = well_depth_factor};

      return {sampledStructure(std::move(radii)), probe};
    };

    // For the routines that measure the void: the probe is a point there and what it is kept out of is the
    // atom's own sphere, so the radius is half the atom's own diameter. The radii here and the probe's below are
    // asked of the table ('radius') and not read off it: an atom whose own pair is of a form without a size, a
    // Buckingham or a Morse pair, was a point, and the void fraction of its framework one.
    auto sampledVoid = [&]() -> SampledStructure
    {
      std::vector<double> radii;
      radii.reserve(crystal.size());
      for (const CrystalAtom &atom : crystal.atoms)
      {
        radii.push_back(well_depth_factor * interactions.radius(atom.type));
      }

      return sampledStructure(std::move(radii));
    };

    // And for the routines that ask what a probe of a size of its own can reach. The probe's centre is kept
    // the two radii apart from the atom's centre, which under the Lorentz-Berthelot rule is the mixed
    // diameter of the pair -- the same inflation the diagram routes apply to their atoms before building
    // anything, so the two are measuring the same void.
    auto sampledVoidFor = [&](const std::string &probeName) -> SampledStructure
    {
      std::optional<std::size_t> probeType = interactions.findType(probeName);
      if (!probeType.has_value())
      {
        throw std::runtime_error(std::format("Unknown probe atom '{}' for the sampled void\n", probeName));
      }

      std::vector<double> radii;
      radii.reserve(crystal.size());
      for (const CrystalAtom &atom : crystal.atoms)
      {
        radii.push_back(well_depth_factor * contactDistance(probeType.value(), atom.type));
      }

      SampledStructure structure = sampledStructure(std::move(radii));
      structure.probeRadius = well_depth_factor * interactions.radius(probeType.value());
      return structure;
    };

    if (state.test(CommandLine::State::TessellationComputation))
    {
      std::cout << "Compute tesselation" << std::endl;

      if (use_gridbased_methods)
      {
        if (use_gpu)
        {
          // The clearance field already names the nearest atom at every point, that being what its distance is
          // measured to, so the tessellation is a report on the field rather than a computation of its own.
          ClearanceGrid grid = ClearanceGrid::compute(geometry, crystal, gridSize);
          grid.writeTessellation(crystal);
        }
      }

      if (use_energy_methods)
      {
        // The same division, by strongest attraction rather than by nearest surface. It depends on the probe
        // in a way the geometric one does not, so which probe was used is part of the answer and goes in the
        // name of the file.
        EnergyTessellation tessellation;
        // (a probe with a charge goes the way of a molecule, of one site: see 'probeIsCharged')
        if (molecule_name.has_value() || probeIsCharged(geometricProbe("probe-He")))
        {
          const LinearProbe molecule = energyMolecule("tessellation", "probe-He");
          tessellation.run(energyBackend(true), interactions, crystal, molecule, iso_value, gridSize,
                           energyOrientations(molecule), temperature);
        }
        else
        {
          tessellation.run(energyBackend(true), interactions, crystal, geometricProbe("probe-He"), iso_value,
                           gridSize);
        }
        std::cout << "iso-surface " << tessellation.totalGravimetricArea << " m^2/g divided among "
                  << tessellation.atoms.size() << " atoms, " << tessellation.undecidedArea
                  << " A^2 of it in no atom's cell" << std::endl;
      }
    }

    if(state.test(CommandLine::State::PSD_BV))
    {
      std::cout << "Compute pore size distribution using the method from the Ban, Vlugt paper" << std::endl;

      // (the device grid only: refused otherwise before the run)
      BanVlugtPoreSizeDistribution s(gridSize);
      s.run(forceField.value(), framework);
    }

    if (state.test(CommandLine::State::SurfaceArea))
    {
      std::cout << "Compute surface area" << std::endl;

      if (use_gridbased_methods && use_gpu)
      {
        std::cout << "Compute the accessible surface area from the clearance grid" << std::endl;

        GridSurfaceArea sa;
        sa.run(geometry, crystal, geometricProbe("probe-N2"), gridSize);
      }

      if (use_apollonius)
      {
        // The area itself is measured rather than sampled unless the sampled estimate is asked for by
        // name, there being no reason to prefer a statistical answer to an exact one at the same cost.
        // Nitrogen for the surface geometry; helium labels which of that area is reachable from outside
        // (same hybrid as the atlas brute-force check).
        ApolloniusSurfaceArea sa;
        sa.run(geometry, crystal, geometricProbe("probe-N2"),
               use_monte_carlo_methods ? ApolloniusSurfaceArea::Method::Sampled
                                       : ApolloniusSurfaceArea::Method::Exact,
               number_of_iterations, number_of_slices, reachabilityProbe(geometricProbe("probe-N2")));
      }
      else if (use_voronoi)
      {
        // The area is measured against the radical network too: it is the same union of atoms and comes
        // to the same total, and what the network then decides is only how that total divides.
        VoronoiSurfaceArea sa;
        sa.run(geometry, crystal, geometricProbe("probe-N2"),
               use_monte_carlo_methods ? VoronoiSurfaceArea::Method::Sampled
                                       : VoronoiSurfaceArea::Method::Exact,
               number_of_iterations, number_of_slices, reachabilityProbe(geometricProbe("probe-N2")));
      }

      // the sampled and the sliced areas, also when asked for by name without --geometric (they ran only with it)
      // (not next to a diagram: --apollonius --monte-carlo and --voronoi --monte-carlo are the sampled estimates
      // on the diagram, done above, and this one ran after them as a second calculation with files of its own. The
      // structure of the sampled routes is then not made either: it was, and was thrown away.)
      const bool standaloneMonteCarloArea = use_monte_carlo_methods && !use_apollonius && !use_voronoi;
      if ((use_geometric_methods || ((use_monte_carlo_methods || use_integration_methods) && !use_energy_methods)) &&
          (standaloneMonteCarloArea || use_integration_methods))
      {
        auto [structure, probe] = sampledSurface(geometricProbe("probe-N2"));

        if (standaloneMonteCarloArea)
        {
          if (use_cpu)
          {
            MC_SurfaceArea sa;
            sa.run(structure, probe, number_of_iterations, number_of_inner_steps);
            std::cout << "surface: " << sa.surfaceArea * structure.gravimetricFactor() << " +/- "
                      << sa.surfaceAreaError * structure.gravimetricFactor() << " m^2/g" << std::endl;
          }

          if (use_gpu)
          {
            MC_OpenCL_SurfaceArea sa;
            sa.run(structure, probe, number_of_iterations, number_of_inner_steps);
            std::cout << "surface: " << sa.surfaceArea * structure.gravimetricFactor() << " +/- "
                      << sa.surfaceAreaError * structure.gravimetricFactor() << " m^2/g" << std::endl;
          }
        }

        if (use_integration_methods)
        {
          if (use_cpu)
          {
            Integration_SurfaceArea sa;
            sa.run(structure, probe, number_of_slices);
          }

          if (use_gpu)
          {
            Integration_OpenCL_SurfaceArea sa;
            sa.run(structure, probe, number_of_slices);
          }
        }
      }

      if (use_energy_methods)
      {
        // As with the void fraction: a molecule with a shape of its own goes through the orientational
        // landscape, anything else is a single site and takes the cheaper route.
        std::optional<LinearProbe> molecule{};
        if (molecule_name.has_value())
        {
          molecule = LinearProbe::named(interactions, molecule_name.value());
          if (!molecule.has_value()) molecule = LinearProbe::singleSite(interactions, molecule_name.value());
          if (!molecule.has_value())
          {
            throw std::runtime_error(
                std::format("Unknown molecule '{}' for the surface area\n", molecule_name.value()));
          }
        }

        if (molecule.has_value())
        {
          // (The orientations of the molecule in hand. A pseudo-atom named with --molecule is one site: it was
          // evaluated in every orientation asked for, each the same as the first.)
          MolecularSurfaceArea sa;
          sa.run(energyBackend(true), interactions, crystal, molecule.value(), iso_value, gridSize,
                 energyOrientations(molecule.value()), surfaceTemperature);
          std::cout << "free-energy surface: " << sa.gravimetricArea << " m^2/g, minimum-energy surface: "
                    << sa.minimumEnergyGravimetricArea << " m^2/g (orientational excess "
                    << sa.orientationalExcess() << ")" << std::endl;
        }
        else if (use_gpu && !probeIsCharged(geometricProbe("probe-N2")))
        {
          // This route builds its field itself and not through the backend, so the blocked pockets the
          // backend would have written onto the field are handed to it to write.
          // (Its field is that of the van der Waals interaction: a probe with a charge takes the route below,
          // as it does on the processor, which runs on the device as well.)
          EnergyOpenCLSurfaceArea sa;
          sa.run(interactions, crystal, iso_value, geometricProbe("probe-N2"), gridSize, blockedPockets(),
                 blocking_ramp, blocking_ceiling);
        }
        else
        {
          // The single-site route has no processor version of its own, so the probe is sent round as a
          // molecule of one site. The two agree exactly, which is what makes the substitution honest.
          std::string probe = geometricProbe("probe-N2");
          std::optional<LinearProbe> single = LinearProbe::singleSite(interactions, probe);
          if (!single.has_value())
          {
            throw std::runtime_error(std::format("Unknown probe atom '{}' for the surface area\n", probe));
          }

          MolecularSurfaceArea sa;
          sa.run(energyBackend(true), interactions, crystal, single.value(), iso_value, gridSize, 1,
                 surfaceTemperature);
          std::cout << "surface: " << sa.gravimetricArea << " m^2/g" << std::endl;
        }
      }
    }

    if (state.test(CommandLine::State::WellSurface))
    {
      LinearProbe molecule = energyMolecule("well surface", "probe-N2");
      std::cout << "Compute the adsorption surface, the well-floor contact sheet, for " << molecule.name << std::endl;

      MolecularWellSurface wells;
      wells.run(energyBackend(), interactions, crystal, molecule, iso_value, gridSize, energyOrientations(molecule),
                surfaceTemperature, analysis_blocking);

      std::cout << "well surface " << wells.surface.gravimetricArea << " m^2/g, mean well depth "
                << wells.surface.meanDepth * Units::EnergyToKelvin << " K, Boltzmann-weighted area "
                << wells.surface.gravimetricWeightedArea << " m^2/g";
      if (wells.surface.filamentVolume > 0.0)
      {
        std::cout << ", filament volume " << wells.surface.filamentVolume << " A^3";
      }
      std::cout << std::endl;
    }

    if (state.test(CommandLine::State::BET))
    {
      LinearProbe molecule = energyMolecule("BET area", "probe-N2");
      std::cout << "Compute the predicted BET surface area for " << molecule.name << " at " << surfaceTemperature
                << " K" << std::endl;

      BETSurfaceArea bet;
      bet.run(energyBackend(), interactions, crystal, molecule, iso_value, gridSize, energyOrientations(molecule),
              surfaceTemperature, analysis_blocking);

      std::cout << "BET " << bet.gravimetricArea << " m^2/g (C = " << bet.cConstant << ", n_m = "
                << bet.monolayerCapacity << " / cell, window " << bet.windowLow << "--" << bet.windowHigh
                << ", saturation " << bet.saturationCapacity << " / cell)"
                << ", sheet " << bet.sheetCapacity << " / cell (" << bet.sheetGravimetricArea
                << " m^2/g), 1-D file " << bet.filamentFileCapacity << " / cell ("
                << bet.filamentFileGravimetricArea << " m^2/g), 2-D midplane " << bet.filamentMidplaneCapacity
                << " / cell (" << bet.filamentMidplaneGravimetricArea << " m^2/g)" << std::endl;
    }

    if (state.test(CommandLine::State::VoidFraction))
    {
      std::cout << "Compute void fraction" << std::endl;

      // The geometric void fraction is the probe-accessible void, split from the void closed off in
      // pockets, which is what zeo++ reports as the accessible volume.
      if (use_gridbased_methods && use_gpu)
      {
        std::cout << "Compute the void volume from the clearance grid" << std::endl;

        GridVoidFraction vf;
        vf.run(geometry, crystal, geometricProbe("probe-He"), gridSize);
      }

      if (use_apollonius)
      {
        // Both how much void there is and how it divides between channels and pockets are measured
        // rather than sampled, unless the sampled estimate is asked for by name. The division falls
        // back on sampling only where the surface cannot supply it, and says so when it does.
        ApolloniusAccessibleVolume av;
        av.run(geometry, crystal, geometricProbe("probe-He"),
               use_monte_carlo_methods ? ApolloniusAccessibleVolume::Method::Sampled
                                       : ApolloniusAccessibleVolume::Method::Exact,
               number_of_iterations, number_of_slices);
      }
      else if (use_voronoi)
      {
        VoronoiAccessibleVolume av;
        av.run(geometry, crystal, geometricProbe("probe-He"),
               use_monte_carlo_methods ? VoronoiAccessibleVolume::Method::Sampled
                                       : VoronoiAccessibleVolume::Method::Exact,
               number_of_iterations, number_of_slices);
      }

      // (not next to a diagram: --apollonius --monte-carlo and --voronoi --monte-carlo are the sampled estimates on
      // the diagram, done above, and this one ran after them as a second calculation with files of its own)
      if (use_monte_carlo_methods && !use_energy_methods && !use_apollonius && !use_voronoi)
      {
        // Throwing points at the cell and counting the ones that land clear of every atom. The fraction
        // needs nothing else and is unbiased; splitting it into the part a probe can reach and the part
        // shut away needs to know what is connected to what, which is what the roadmap is for.
        std::cout << "Compute the void fraction and pore volume by sampling the void" << std::endl;

        SamplingBackend sampling = use_gpu ? samplingBackendOpenCL() : samplingBackendCPU();
        SampledStructure probedVoid = sampledVoidFor(geometricProbe("probe-He"));

        MC_PoreVolume volume;
        volume.run(probedVoid,
                   SampledRoadmap::build(probedVoid, sampling, number_of_iterations, number_of_inner_steps));

        std::cout << "void fraction " << volume.voidFraction << " +/- " << volume.voidFractionError << ", of which "
                  << volume.accessibleVolumeFraction << " accessible and " << volume.inaccessibleVolumeFraction
                  << " shut in " << volume.numberOfPockets << " pocket(s)" << std::endl;
        std::cout << "pore volume " << volume.gravimetricVoidVolume << " cm^3/g, of which "
                  << volume.gravimetricAccessibleVolume << " cm^3/g a probe can reach" << std::endl;
      }

      if (use_energy_methods && use_monte_carlo_methods)
      {
        // Widom insertion samples the same average the grid route sums, at random points rather than on a
        // lattice, and --monte-carlo asks for the sampled estimate here as it does for the geometric
        // properties. It shares no arithmetic with the field routes, so its agreeing with them is worth
        // something.
        // (The probe is the one asked for with --probe, helium where none is: the line names it. It said 'helium'
        // for the insertions of every probe.)
        const std::string widomProbe = geometricProbe("probe-He");
        // The insertions are of the van der Waals interaction alone. Those of a probe with a charge were
        // reported as if they were of the ion; the field routes include its electrostatics.
        if (probeIsCharged(widomProbe))
        {
          throw std::runtime_error(std::format(
              "--void-fraction --energy --monte-carlo: the probe '{}' carries a charge, and the insertions leave "
              "the electrostatic energy out; leave out --monte-carlo for the void fraction from the energy grid, "
              "which includes it\n",
              widomProbe));
        }
        EnergyVoidFraction vf;
        vf.run(interactions, crystal, widomProbe, number_of_iterations, number_of_inner_steps, temperature,
               blockedPockets(), blocking_ramp, blocking_ceiling);
        std::cout << "average of exp(-U/kT) of " << widomProbe << ": " << vf.boltzmannAverage << " at " << temperature
                  << " K, over " << vf.numberOfInsertions << " insertions" << std::endl;
      }
      else if (use_energy_methods)
      {
        // A molecule with a shape of its own goes through the orientational landscape; anything else is a
        // single site and takes the cheaper route, the two agreeing when the molecule named is one site.
        std::optional<LinearProbe> molecule{};
        if (molecule_name.has_value())
        {
          molecule = LinearProbe::named(interactions, molecule_name.value());
          if (!molecule.has_value()) molecule = LinearProbe::singleSite(interactions, molecule_name.value());
          if (!molecule.has_value())
          {
            throw std::runtime_error(std::format("Unknown molecule '{}' for the void fraction\n",
                                                 molecule_name.value()));
          }
        }

        if (molecule.has_value())
        {
          // (The orientations of the molecule in hand. A pseudo-atom named with --molecule is one site: it was
          // evaluated in every orientation asked for, each the same as the first, and the pore volume below,
          // which asks for the one, then built the landscape a second time.)
          MolecularVoidFraction vf;
          vf.run(energyBackend(), interactions, crystal, molecule.value(), gridSize,
                 energyOrientations(molecule.value()), temperature);
          std::cout << "average of exp(-A/kT): " << vf.boltzmannAverage
                    << (vf.readsAsFraction ? " (reads as a void fraction)"
                                           : " (above one, so a Henry coefficient rather than a fraction)")
                    << ", K_H = " << vf.henryCoefficient << " mol/kg/Pa" << std::endl;
        }
        else if (use_gpu && !probeIsCharged(geometricProbe("probe-He")))
        {
          // As with the surface area: the field is this route's own, so the blocked pockets go with it.
          // (And as there a probe with a charge takes the route below: this field has no electrostatics, and
          // the pore volume that follows it is of the field that has.)
          EnergyOpenCLVoidFraction vf;
          vf.run(interactions, crystal, geometricProbe("probe-He"), gridSize, temperature, blockedPockets(),
                 blocking_ramp, blocking_ceiling);
        }
        else
        {
          // The single-site route has no processor version of its own, so the probe is sent round as a
          // molecule of one site. The two agree exactly, which is what makes the substitution honest.
          std::string probe = geometricProbe("probe-He");
          std::optional<LinearProbe> single = LinearProbe::singleSite(interactions, probe);
          if (!single.has_value())
          {
            throw std::runtime_error(std::format("Unknown probe atom '{}' for the void fraction\n", probe));
          }

          MolecularVoidFraction vf;
          vf.run(energyBackend(), interactions, crystal, single.value(), gridSize, 1, temperature);
          std::cout << "average of exp(-U/kT): " << vf.boltzmannAverage
                    << (vf.readsAsFraction ? " (reads as a void fraction)"
                                           : " (above one, so a Henry coefficient rather than a fraction)")
                    << ", K_H = " << vf.henryCoefficient << " mol/kg/Pa" << std::endl;
        }

        // The average above is one reading of how much room there is and it is not a volume. Counting the
        // region the molecule can occupy is the other, and it is the one that comes out in Å³ and cm³/g and
        // can be set beside a geometric table. Both are read off the same landscape, which is built once.
        EnergyPoreVolume pv;
        const LinearProbe poreVolumeMolecule = energyMolecule("pore volume", "probe-He");
        pv.run(energyBackend(), interactions, crystal, poreVolumeMolecule, iso_value, gridSize,
               energyOrientations(poreVolumeMolecule), temperature, blocking_threshold);
        std::cout << "pore volume " << pv.gravimetricVoidVolume << " cm^3/g, of which "
                  << pv.gravimetricReachableVolume << " cm^3/g the molecule can reach; by Boltzmann weight "
                  << pv.gravimetricBoltzmannVolume << " cm^3/g" << std::endl;
      }
    }

    if (state.test(CommandLine::State::PSD) || state.test(CommandLine::State::PSDPeaks))
    {
      const bool peaksOnly = state.test(CommandLine::State::PSDPeaks);
      // The distribution itself is a closed form over the surface of the framework, so it is evaluated rather
      // than sampled unless the sampled estimate is asked for by name. Helium is the accessibility / blocking
      // Helium is the accessibility / blocking probe. By default the diameter floor is zero (hybrid):
      // helium-sealed pockets are filled by their blocking spheres and the bare pore-size distribution of
      // the remaining void is reported. --pore-size-distribution-probe-floor He restores the probe-occupiable
      // curve, flat below the helium diameter. The open whole-void curve is not computed for the hybrid.
      // --psd-peaks keeps the same conventions but evaluates only the discrete room-size spikes.
      std::string psdAccessProbe = geometricProbe("probe-He");
      double psdFloorRadius = 0.0;
      if (psd_floor_probe.has_value())
      {
        // the name as given first, a force field of one's own not having to call its probes 'probe-'
        std::string floorName = psd_floor_probe.value();
        std::optional<std::size_t> floorType = geometry.findType(floorName);
        if (!floorType.has_value() && !floorName.starts_with("probe-"))
        {
          floorName = "probe-" + floorName;
          floorType = geometry.findType(floorName);
        }
        if (!floorType.has_value())
        {
          throw std::runtime_error(
              std::format("Unknown probe '{}' for --pore-size-distribution-probe-floor\n", floorName));
        }
        psdFloorRadius = geometry.radius(floorType.value());
      }
      if (use_gridbased_methods && use_gpu)
      {
        if (peaksOnly)
        {
          std::cout << "Warning: --psd-peaks is implemented for the exact diagram routes; "
                       "falling back to the full grid pore-size distribution" << std::endl;
        }
        std::cout << "Compute the pore-size distribution from the clearance grid" << std::endl;

        GridPoreSizeDistribution psd;
        psd.run(geometry, crystal, psdAccessProbe, gridSize, maximum_range, number_of_bins);
      }

      if (use_apollonius)
      {
        std::cout << (peaksOnly ? "Compute pore-size peaks from the Apollonius diagram"
                                : "Compute the pore-size distribution from the Apollonius diagram")
                  << std::endl;
        ApolloniusPoreSizeDistribution psd;
        psd.run(geometry, crystal, psdAccessProbe, maximum_range, number_of_bins,
                number_of_slices.value_or(1), psdFloorRadius, peaksOnly);
        if (peaksOnly)
        {
          std::cout << psd.curve.probeAccessibleSpikes.size() << " peaks, largest room "
                    << psd.curve.probeAccessibleLargestDiameter << " A, in " << psd.curve.seconds << " s ("
                    << psd.curve.numberOfEvaluations << " surface evaluations)" << std::endl;
        }
      }
      else if (use_voronoi)
      {
        std::cout << (peaksOnly ? "Compute pore-size peaks from the radical (Voronoi) network"
                                : "Compute the pore-size distribution from the radical (Voronoi) network")
                  << std::endl;
        VoronoiPoreSizeDistribution psd;
        psd.run(geometry, crystal, psdAccessProbe, maximum_range, number_of_bins,
                number_of_slices.value_or(1), psdFloorRadius, peaksOnly);
        if (peaksOnly)
        {
          std::cout << psd.curve.probeAccessibleSpikes.size() << " peaks, largest room "
                    << psd.curve.probeAccessibleLargestDiameter << " A, in " << psd.curve.seconds << " s ("
                    << psd.curve.numberOfEvaluations << " surface evaluations)" << std::endl;
        }
      }

      if (use_monte_carlo_methods)
      {
        if (peaksOnly)
        {
          std::cout << "Warning: --psd-peaks is not implemented for Monte Carlo PSD; skipping" << std::endl;
        }
        else
        {
          SampledStructure structure = sampledVoid();

          if (use_cpu)
          {
            // (the bins asked for with --number-of-bins, which the Monte Carlo route alone ignored)
            MC_PoreSizeDistribution psd(number_of_bins.value_or(1000));
            psd.run(structure, number_of_iterations, number_of_inner_steps, maximum_range);
          }

          if (use_gpu)
          {
            MC_OpenCL_PoreSizeDistribution psd(number_of_bins.value_or(1000));
            psd.run(structure, number_of_iterations, number_of_inner_steps, maximum_range);
          }
        }
      }

      if (use_energy_methods)
      {
        if (peaksOnly)
        {
          // (an energy route to the peaks would read the blocked field: 'energyRouteReadsBlocking' leaves
          // --psd-peaks out because there is none)
          std::cout << "Warning: --psd-peaks is not implemented for energy-based PSD; skipping" << std::endl;
        }
        else
        {
          // As with the surface area: a molecule with a shape of its own goes through the orientational
          // landscape, and anything else is sent round as a molecule of one site, which the landscape
          // reproduces exactly.
          LinearProbe molecule = energyMolecule("pore-size distribution", "probe-N2");
          std::size_t orientations = energyOrientations(molecule);

          EnergyPoreSizeDistribution psd;
          psd.run(energyBackend(), interactions, crystal, molecule, iso_value, gridSize, orientations,
                  temperature, blocking_threshold, true, 1e-6, maximum_range, number_of_bins);
          std::cout << "largest sphere the void holds: " << poreDiameterText(psd.largestDiameter)
                    << " A, void fraction at this level "
                    << psd.voidFraction << ", running in " << psd.dimensionality << " directions" << std::endl;
          std::cout << "mean pore per unit volume " << poreDiameterText(psd.volumetricMeanDiameter)
                    << " A, per molecule " << poreDiameterText(psd.occupancyMeanDiameter) << " A, with "
                    << psd.reachableOccupancyFraction
                    << " of the molecules in reachable void" << std::endl;
        }
      }
    }

    if (state.test(CommandLine::State::PoreAnalysis))
    {
      // Helium for geometric channel/pocket labeling, matching void fraction and blocking. Energy pore
      // analysis below stays on nitrogen (adsorption). Di/Df/Dif on the diagram routes still come from the
      // same network pruned at this probe.
      std::string probe = geometricProbe("probe-He");

      bool onTheGrid = use_gridbased_methods && use_gpu;

      if (onTheGrid)
      {
        std::cout << "Compute pore diameters and channels from the clearance grid" << std::endl;

        GridPoreAnalysis analysis;
        analysis.run(geometry, crystal, probe, gridSize);
      }

      if (use_energy_methods)
      {
        LinearProbe molecule = energyMolecule("pore analysis", "probe-N2");
        std::cout << "Compute pore diameters and channels from the energy landscape for " << molecule.name
                  << std::endl;

        EnergyPoreAnalysis analysis;
        analysis.run(energyBackend(), interactions, crystal, molecule, iso_value, gridSize,
                     energyOrientations(molecule), temperature);

        // The levels are the answers with no parameter in them, so they are the ones worth putting on the
        // screen; the lengths need the iso-value and are left to the file.
        std::cout << "Di " << analysis.levels.deepestWell * Units::EnergyToKelvin << " K";
        if (analysis.levels.percolates)
        {
          std::cout << ", Df " << analysis.levels.percolationBarrier * Units::EnergyToKelvin << " K ("
                    << analysis.levels.percolationBarrier / (Units::KB * temperature) << " kT), Dif "
                    << analysis.levels.deepestWellOnPath * Units::EnergyToKelvin << " K, running in "
                    << analysis.levels.dimensionalityWithin(Units::KB * temperature).first << " direction(s)";
        }
        else
        {
          std::cout << ", and no path through the crystal at any energy";
        }
        std::cout << std::endl;
        std::cout << "on the contour: Di " << analysis.diameters.includedSphereDiameter << " A, Df "
                  << analysis.diameters.freeSphereDiameter << " A, Dif "
                  << analysis.diameters.includedAlongFreePathDiameter << " A" << std::endl;
      }

      if (use_monte_carlo_methods)
      {
        std::cout << "Compute pore diameters, channels and window shapes by sampling the void" << std::endl;

        // The diameters and the windows are measured with a point probe, as the diagram routes measure
        // theirs; the channels are what the named probe can travel, so they are sampled against its own
        // contact radii. Each of the two roadmaps is built once and read three times over.
        SamplingBackend sampling = use_gpu ? samplingBackendOpenCL() : samplingBackendCPU();

        SampledStructure pointProbe = sampledVoid();
        SampledRoadmap voidMap =
            SampledRoadmap::build(pointProbe, sampling, number_of_iterations, number_of_inner_steps);

        MC_PoreDiameters diameters;
        diameters.run(pointProbe, voidMap);

        MC_WindowShape windows;
        windows.run(pointProbe, voidMap);

        SampledStructure probedVoid = sampledVoidFor(probe);
        MC_Channels channels;
        channels.run(probedVoid,
                     SampledRoadmap::build(probedVoid, sampling, number_of_iterations, number_of_inner_steps));

        // Every one of these is a lower bound, so it is worth saying what it was read from: a run whose
        // sample is too small says so by finding too few points in the void, not by scattering.
        std::cout << "Di " << diameters.result.includedSphereDiameter << " A";
        if (diameters.percolates)
        {
          std::cout << ", Df " << diameters.result.freeSphereDiameter << " A, Dif "
                    << diameters.result.includedAlongFreePathDiameter << " A";
        }
        else
        {
          std::cout << ", and no path through the crystal was found";
        }
        std::cout << std::endl;
        std::cout << "from " << voidMap.numberOfVoidSamples << " points in the void of " << voidMap.numberOfSamples
                  << " thrown (void fraction " << voidMap.voidFraction << "), " << voidMap.numberOfLinks
                  << " links, " << voidMap.numberOfPocketCentres << " pocket centres, on " << voidMap.backend
                  << std::endl;

        if (windows.freeSphere.measured)
        {
          std::cout << "Df window: free width " << windows.freeSphere.smallestFreeWidth << " - "
                    << windows.freeSphere.largestFreeWidth << " A, ellipse " << windows.freeSphere.minorAxis
                    << " x " << windows.freeSphere.majorAxis << " A, ring of "
                    << windows.freeSphere.boundingAtoms << " atoms" << std::endl;
        }

        std::cout << channels.numberOfChannels << " channel(s) and " << channels.numberOfPockets
                  << " pocket(s) for " << probe << ", running in " << channels.dimensionality
                  << " direction(s), holding " << channels.channelShareOfVoid << " of the void" << std::endl;
      }

      if (use_apollonius)
      {
        std::cout << "Compute pore diameters and channels from the Apollonius diagram" << std::endl;

        ApolloniusPoreAnalysis analysis;
        analysis.run(geometry, crystal, probe);
      }
      else if (!onTheGrid && (use_voronoi || !(use_energy_methods || use_monte_carlo_methods)))
      {
        // The Voronoi route is what a run that named no route at all gets. Asking for the energy one counts
        // as naming a route, so it is not also given this one behind its back.
        std::cout << "Compute pore diameters and channels from the Voronoi network" << std::endl;

        VoronoiPoreDiameters diameters;
        diameters.run(geometry, crystal);

        // Both analyses read the same network, and building it costs more than either of them.
        VoronoiChannels channels;
        channels.run(geometry, crystal, probe, diameters.network);
      }
    }

    if (state.test(CommandLine::State::BlockingSpheres))
    {
      // Helium by default, same probe as the accessible void / BF blocking audit. Nitrogen remains the
      // default for the energy-landscape blocking route below (BET / adsorption).
      std::string probe = geometricProbe("probe-He");

      // The spheres come from the surfaces of the pockets themselves; the network is there for the cluster the
      // surfaces cannot place and for the sampled fallback, so it is worth saying which of the two was used.
      auto report = [](std::size_t spheres, bool measured, const std::string &reason)
      {
        std::cout << spheres << (measured ? " spheres, one per pocket, measured from its own surface"
                                          : " spheres, sampled: " + reason)
                  << std::endl;
      };

      bool onTheGrid = use_gridbased_methods && use_gpu;

      if (onTheGrid)
      {
        std::cout << "Compute blocking spheres from the clearance grid" << std::endl;

        GridBlockingSpheres blocks;
        blocks.run(geometry, crystal, probe, gridSize);
        std::cout << blocks.spheres.size() << " spheres, covering " << blocks.numberOfPockets << " pockets"
                  << std::endl;
      }

      if (use_energy_methods)
      {
        LinearProbe molecule = energyMolecule("blocking spheres", "probe-N2");
        std::cout << "Compute blocking spheres from the energy landscape for " << molecule.name << std::endl;

        EnergyBlockingSpheres blocks;
        blocks.run(unblockedEnergyBackend(), interactions, crystal, molecule, iso_value, gridSize,
                   energyOrientations(molecule), temperature, blocking_threshold);

        std::cout << blocks.spheres.size() << " spheres over " << blocks.numberOfBlockedCavities
                  << " pieces too deep to leave, at " << blocking_threshold << " kT" << std::endl;
        if (blocks.numberOfLeakyCavities > 0)
        {
          std::cout << blocks.numberOfLeakyCavities << " further piece(s), holding " << blocks.leakyFraction
                    << " of the cell, do not run anywhere but are left open: the molecule gets out of them"
                    << std::endl;
        }
      }

      if (use_monte_carlo_methods)
      {
        // The pockets are the pieces of the roadmap that run nowhere, and the spheres are grown over the
        // points in them. Unlike the surface routes this one can miss a cavity no point landed in, so what
        // it found is printed beside what it wrote.
        std::cout << "Compute blocking spheres by sampling the void" << std::endl;

        SamplingBackend sampling = use_gpu ? samplingBackendOpenCL() : samplingBackendCPU();
        SampledStructure probedVoid = sampledVoidFor(probe);

        MC_BlockingPockets blocks;
        blocks.run(probedVoid,
                   SampledRoadmap::build(probedVoid, sampling, number_of_iterations, number_of_inner_steps));

        std::cout << blocks.spheres.size() << " spheres over " << blocks.numberOfCoveredPockets << " of "
                  << blocks.numberOfPockets << " pocket(s), holding " << blocks.blockedFractionOfVoid
                  << " of the sampled void" << std::endl;
      }

      if (use_apollonius)
      {
        std::cout << "Compute blocking spheres from the Apollonius diagram" << std::endl;

        ApolloniusBlockingSpheres blocks;
        blocks.run(geometry, crystal, probe);
        report(blocks.cavities.size(), blocks.measured, blocks.fallbackReason);
      }
      else if (!onTheGrid && !use_monte_carlo_methods && (use_voronoi || !use_energy_methods))
      {
        // As with the pore analysis: this is the route a run that named none gets, and asking for the energy
        // one is naming one.
        std::cout << "Compute blocking spheres from the Voronoi network" << std::endl;

        VoronoiBlockingSpheres blocks;
        blocks.run(geometry, crystal, probe);
        report(blocks.cavities.size(), blocks.measured, blocks.fallbackReason);
      }
    }

    if (state.test(CommandLine::State::BruteForce))
    {
      std::cout << "Check the exact geometry against brute force" << std::endl;

      BruteForceSettings settings{.spacing = brute_force_spacing,
                                  .samplesPerAtom = brute_force_samples,
                                  .volumePoints = brute_force_points,
                                  .subdivisions = number_of_slices.value_or(1),
                                  .skipSolventExcluded = brute_force_skip_excluded};

      // Nitrogen for the accessible-surface geometry and total area; helium labels which of that area is
      // reachable from outside (N₂ walls He can reach), and also defines the excluded surface, the blocking
      // spheres, and the void — so sealed for blocking matches the accessible void.
      BruteForceValidation validation;
      validation.run(geometry, crystal, geometricProbe("probe-N2"),
                     reachabilityProbe(geometricProbe("probe-N2")), settings);

      std::size_t disagreements = validation.numberOfDisagreements();
      std::cout << validation.checks.size() - disagreements << " of " << validation.checks.size()
                << " checks agree";
      if (disagreements > 0)
      {
        std::cout << "; see " << framework.name << ".brute-force.txt for which";
      }
      std::cout << std::endl;
    }

    if (state.test(CommandLine::State::PercolationBarrier))
    {
      // The barrier is a property of a molecule in a framework rather than of the framework alone, so the
      // probe is the one the energy routes use rather than the geometric stand-in, and it is not swapped for
      // a bare radius when the run is asked for zeo++ conventions.
      // A molecule named here is one with a shape of its own, and it is carried through the orientational
      // route. Anything else is a single site and goes the cheaper way, the two agreeing exactly when the
      // molecule named happens to be a single site.
      // A name is looked for among the molecules with a shape first, and failing that among the pseudo-atoms,
      // so that a single site can be sent the long way round. That is not only a convenience: a single site
      // has to come back from the orientational route with exactly what the direct route gives, and being
      // able to ask for it is what makes that comparable.
      std::optional<LinearProbe> molecule{};
      if (molecule_name.has_value())
      {
        molecule = LinearProbe::named(interactions, molecule_name.value());
        if (!molecule.has_value()) molecule = LinearProbe::singleSite(interactions, molecule_name.value());
      }

      // A probe with a charge is carried through the same route, as a molecule of one site in its one
      // orientation: the direct route below reads a field of the van der Waals interaction alone, and gave the
      // barrier of an ion without its electrostatics.
      if (!molecule_name.has_value() && probeIsCharged(geometricProbe("probe-N2")))
      {
        molecule = LinearProbe::singleSite(interactions, geometricProbe("probe-N2"));
      }

      if (molecule_name.has_value() && !molecule.has_value())
      {
        throw std::runtime_error(
            std::format("Unknown molecule '{}' for the energy barrier; the ones with a shape of their own are {}, "
                        "and any pseudo-atom may be named with --probe instead\n",
                        molecule_name.value(), [] {
                          std::string names;
                          for (const std::string &name : LinearProbe::builtInNames())
                            names += (names.empty() ? "" : ", ") + name;
                          return names;
                        }()));
      }

      if (molecule.has_value())
      {
        // The orientations of the molecule in hand, as on the other routes: the one of a single site, whether
        // it is the charged probe above or a pseudo-atom named with --molecule. The latter was turned through
        // every orientation asked for, each the same as the first.
        const std::size_t barrierOrientations = energyOrientations(molecule.value());

        std::cout << "Compute the percolation barrier for " << molecule->name << " over " << barrierOrientations
                  << " orientation" << (barrierOrientations == 1 ? "" : "s") << std::endl;

        MolecularEnergyBarrier barrier;
        barrier.run(energyBackend(), interactions, crystal, molecule.value(), gridSize, barrierOrientations,
                    temperature);

        if (barrier.fromFreeEnergy.percolates)
        {
          std::cout << "barrier " << barrier.fromFreeEnergy.percolationBarrier * Units::EnergyToKelvin << " K ("
                    << barrier.fromFreeEnergy.percolationBarrier / (Units::KB * temperature) << " kT at "
                    << temperature << " K), running in "
                    << barrier.fromFreeEnergy.dimensionalityWithin(Units::KB * temperature).first
                    << " direction(s); orientation costs "
                    << barrier.orientationalPenalty * Units::EnergyToKelvin << " K of it" << std::endl;
        }
        if (barrier.grid.chargesIgnored)
        {
          std::cout << "warning: " << molecule->name
                    << " carries partial charges that this landscape does not act on" << std::endl;
        }
        else if (barrier.grid.chargesIncluded && barrier.potential.largestFrameworkCharge == 0.0)
        {
          std::cout << "warning: every framework atom is neutral, so the electrostatics did nothing; pass "
                       "--charges-from pseudo-atoms to take charges from the force field"
                    << std::endl;
        }
      }
      else
      {
        std::string probe = geometricProbe("probe-N2");

        std::cout << "Compute the percolation barrier from the probe energy grid" << std::endl;

        EnergyBarrier barrier;
        barrier.run(energyBackend(), interactions, crystal, probe, gridSize, temperature);

        if (barrier.percolates)
        {
          std::cout << "barrier " << barrier.percolationBarrier * Units::EnergyToKelvin << " K ("
                    << barrier.percolationBarrier / (Units::KB * temperature) << " kT at " << temperature
                    << " K), running in " << barrier.dimensionalityWithin(Units::KB * temperature).first
                    << " direction(s)" << std::endl;
        }
      }
    }

    if (state.test(CommandLine::State::EnergyGrid))
    {
      // the indices before the output file: opening it truncates a file of that name, which a refused index left
      // empty
      for (std::size_t pseudoAtomIdx : pseudoAtomsGrid)
      {
        if (pseudoAtomIdx >= forceField->pseudoAtoms.size())
        {
          throw std::runtime_error(std::format("-e: pseudo-atom index {} is out of range (the force field has {})\n",
                                               pseudoAtomIdx, forceField->pseudoAtoms.size()));
        }
      }
      HDF5Writer h5File(
          std::format("{}_{}_{}.h5", framework.name,
                      (order == ForceFieldSettings::InterpolationScheme::Tricubic) ? "Tricubic" : "Triquintic",
                      (gridType == ForceFieldSettings::InterpolationGridType::LennardJones) ? "LennardJones" : "Ewald"));
      // the automatic cut-offs and the Ewald alpha follow from the box, as in a simulation of this framework: the
      // number of unit cells is the one the input reader takes, enough for the minimum-image convention of the cut-offs
      // that are given (the framework of the analyses is a single unit cell, whose half width shrank an automatic
      // cut-off next to a given one)
      const double givenCutOff =
          std::max({forceField->cutOffFrameworkVDWAutomatic ? 0.0 : forceField->cutOffFrameworkVDW,
                    forceField->cutOffMoleculeVDWAutomatic ? 0.0 : forceField->cutOffMoleculeVDW,
                    forceField->useCharge && !forceField->cutOffCoulombAutomatic ? forceField->cutOffCoulomb : 0.0});
      int3 systemCells = framework.simulationBox.smallestNumberOfUnitCellsForMinimumImagesConvention(givenCutOff);
      systemCells.x = std::max(systemCells.x, std::int32_t{1});
      systemCells.y = std::max(systemCells.y, std::int32_t{1});
      systemCells.z = std::max(systemCells.z, std::int32_t{1});
      const auto systemBox = framework.simulationBox.scaled(systemCells);
      forceField->initializeAutomaticCutOff(systemBox);
      forceField->initializeEwaldParameters(systemBox);
      for (std::size_t pseudoAtomIdx : pseudoAtomsGrid)
      {
        InterpolationEnergyGrid grid(framework.simulationBox, double3{},
                                     gridSize, order);
        std::ostream nullStream{nullptr};
        grid.makeFrameworkInterpolationGrid(nullStream, gridType, forceField.value(), framework,
                                   (gridType == ForceFieldSettings::InterpolationGridType::LennardJones)
                                       ? forceField->cutOffFrameworkVDW
                                       : forceField->cutOffCoulomb,
                                   pseudoAtomIdx);

        // unpreferable copy implementation to reorder fortran layout of grid data to c layout; the grid holds
        // 'numberOfGridPoints' points along each axis (the end planes included)
        const std::size_t nx = grid.numberOfGridPoints.x;
        const std::size_t ny = grid.numberOfGridPoints.y;
        const std::size_t nz = grid.numberOfGridPoints.z;
        std::vector<double> reordered(grid.data.size());
        std::mdspan<double, std::dextents<std::size_t, 4>, std::layout_left> spanFortran(
            grid.data.data(), std::to_underlying(order), nx, ny, nz);
        std::mdspan<double, std::dextents<std::size_t, 4>> spanC(reordered.data(), std::to_underlying(order), nx, ny,
                                                                 nz);

        for (std::size_t v = 0; v < std::to_underlying(order); v++)
        {
          for (std::size_t ix = 0; ix < nx; ix++)
          {
            for (std::size_t iy = 0; iy < ny; iy++)
            {
              for (std::size_t iz = 0; iz < nz; iz++)
              {
                spanC[v, ix, iy, iz] = spanFortran[v, ix, iy, iz];
              }
            }
          }
        }

        h5File.createDataset<double>("/", forceField->pseudoAtoms[pseudoAtomIdx].name,
                                     {std::to_underlying(order), nx, ny, nz}, {});
        h5File.writeVector<double>("/", forceField->pseudoAtoms[pseudoAtomIdx].name, reordered);
      }
    }
  }
}
