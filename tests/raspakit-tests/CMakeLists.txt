add_executable(unit_tests_raspakit
  latent_api_fixes.cpp
  driver_property_fixes.cpp
  energy_zero_epsilon.cpp
  energy_molecular_cutoff.cpp
  energy_legacy_void_fraction.cpp
  energy_single_site_routes.cpp
  energy_field_cache.cpp
  energy_field_check.cpp
  energy_coulomb_hole.cpp
  cbmc_interactions.cpp
  cbmc_move_statistics.cpp
  replica_round_trips.cpp
  move_statistics_window.cpp
  move_statistics_optimize.cpp
  energy_decomposition.cpp
  gradients.cpp
  spatial_decomposition.cpp
  mc_cell_list.cpp
  end_to_end_acf.cpp
  translation_smart_mc.cpp
  translation_rotation_smart_mc.cpp
  integrators.cpp
  constraints.cpp
  system_bookkeeping.cpp
  pbc.cpp
  pore_size_distribution_ban_vlugt.cpp
  spacegroup.cpp
  dudlambda.cpp
  coulomb_real_space_methods.cpp
  ewald.cpp
  ewald_real_space_table.cpp
  ewald_exclusion_multi_molecule.cpp
  wolf_exclusion.cpp
  wolf_strain_polarization.cpp
  insertion_deletion.cpp
  mc.cpp
  pressure.cpp
  barostat_virial.cpp
  static_energy.cpp
  interpolation_energy_grid.cpp
  component_per_atom_charges.cpp
  lammps_export.cpp
  amber_prmtop.cpp
  forcefield_options.cpp
  framework_intramolecular_reader.cpp
  framework_vdw_replicas.cpp
  rigid_gradient.cpp
  electrostatic_potential.cpp
  electrostatic_field.cpp
  electrostatic_polarization.cpp
  mutual_polarization.cpp
  nist_water_1.cpp
  nist_water_2.cpp
  nist_water_3.cpp
  nist_water_4.cpp
  hessian_inter_lennard_jones.cpp
  hessian_inter_real_ewald.cpp
  tricubic_derivative_inter_lennard_jones.cpp
  triquintic_derivative_inter_lennard_jones.cpp
  tricubic_derivative_inter_real_ewald.cpp
  triquintic_derivative_inter_real_ewald.cpp
  intramolecular_energy_gradient_strain_bonds.cpp
  intramolecular_energy_gradient_strain_bends.cpp
  intramolecular_energy_gradient_strain_pairs.cpp
  pair14_parameters.cpp
  minimization_hessian_bond.cpp
  minimization_hessian_bend.cpp
  minimization_hessian_torsion.cpp
  minimization_hessian_cross.cpp
  minimization_hessian_intermolecular.cpp
  minimization_hessian_intermolecular_rigid.cpp
  minimization_hessian_framework.cpp
  minimization_hessian_mixed_framework.cpp
  minimization_hessian_ewald.cpp
  minimization_hessian_wolf.cpp
  minimization_driver.cpp
  minimization_variable_cell.cpp
  elastic_constants.cpp
  normal_modes.cpp
  force_constants.cpp
  phonon_dispersion.cpp
  polarization_phonon.cpp
  rotation_matrix.cpp
  vdw_potentials.cpp
  phast.cpp
  vdw_switching.cpp
  cmap.cpp
  cff_cross_mixing.cpp
  internal_potentials.cpp
  janaf.cpp
  nasa_polynomials.cpp
  partition_function.cpp
  voronoi.cpp
  apollonius.cpp
  voronoi_analysis.cpp
  apollonius_pore_analysis.cpp
  exact_regression.cpp
  cif_reader.cpp
  pacman_charge.cpp
  solute_tempering.cpp
  polymer_tacticity.cpp
  polymer_network_statistics.cpp
  polymer_chains.cpp
  connectivity_table.cpp
  dctst_window.cpp
  dctst_geometry_fixes.cpp
  external_field.cpp
  opencl_device.cpp
  forcefield_reader_and_export_fixes.cpp
  minimization_step_and_layout_fixes.cpp
  device_kernel_overflow_fixes.cpp
  dctst_and_nldft_driver_fixes.cpp
  tmmc_ceiling_and_gradient_fixes.cpp
  pre_isotherm_and_joint_tmmc_fixes.cpp
  polarization_dipole_and_polymer_fixes.cpp
  given_value_validation_fixes.cpp
  mbx_host_and_input_fixes.cpp
  main.cpp)

raspa_target_link_libraries(unit_tests_raspakit)
# With ThinLTO, Mach-O lld can retain a second, empty unwind record at
# the same address as a live function. This aborts EXPECT_THROW in the
# spatial polymer test. Strip the unused records at the final link.
if(APPLE AND CMAKE_INTERPROCEDURAL_OPTIMIZATION AND CMAKE_CXX_COMPILER_LINKER_ID STREQUAL "LLD")
  target_link_options(unit_tests_raspakit PRIVATE "LINKER:-dead_strip")
endif()
target_link_libraries(unit_tests_raspakit PUBLIC
                      raspakit
                      structurekit
                      GTest::gtest
                      GTest::gtest_main
                      GTest::gmock
                      GTest::gmock_main)

gtest_add_tests(TARGET unit_tests_raspakit TEST_SUFFIX .noArgs TEST_LIST noArgsTests)

if(BUILD_MAC_PACKAGE)
  install(CODE "execute_process(COMMAND
      codesign --force --options runtime --timestamp --sign \"Developer ID Application: David Dubbeldam (24U2ZRZ6SC)\"  
      \"tests/raspakit-tests/unit_tests_raspakit\")" COMPONENT unit_tests)
endif()

install(TARGETS unit_tests_raspakit DESTINATION share/raspa3/tests COMPONENT unit_tests)
