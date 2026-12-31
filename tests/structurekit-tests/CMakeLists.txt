add_executable(unit_tests_structurekit
  grid_area_curve.cpp
  grid_blocking_cover.cpp
  grid_percolation.cpp
  grid_pore_size.cpp
                       grid_surface_curvature.cpp
  grid_surface_area.cpp
  grid_clearance.cpp
  opencl_handles.cpp
  opencl_grid_limits.cpp
  sampling_backend_opencl.cpp
  sampled_roadmap.cpp
  sampled_structure.cpp
  mc_pore_size_distribution.cpp
  sampled_surface_area.cpp
  brute_force_pore_volume.cpp
  hybrid_pore_size_floor.cpp
                       energy_well_surface.cpp
                       energy_bet_area.cpp
                       energy_nldft.cpp
                       structurekit_edge_cases.cpp
                       energy_isosurface.cpp
                       energy_well_field.cpp
                       energy_molecular_wall.cpp
  structure_parallel.cpp
  unit_cell.cpp
  exact_sphere_sweep.cpp
  exact_union_volume.cpp
  exact_void_split.cpp
  exact_solvent_excluded.cpp
  exact_pore_size_distribution.cpp
  boundary_components.cpp
  apollonius_surface_area.cpp
  voronoi_network_peaks.cpp
  voronoi_network_cell_vertices.cpp
  voronoi_network_windows.cpp
  voronoi_network_orientation.cpp
  pore_accessibility_pruned_nodes.cpp
  pore_diameters.cpp
  brute_force_diameters.cpp
  blocking_spheres.cpp
  brute_force_blocking_pockets.cpp
  brute_force_pore_spikes.cpp
  brute_force_solvent_excluded.cpp
  empty_structures.cpp
  apollonius_pockets_filled.cpp
  exact_surface_and_void_split_fixes.cpp
  voronoi_network_and_window_fixes.cpp
  accessibility_and_sampled_route_fixes.cpp
  bet_window_and_lattice_fixes.cpp
  nldft_well_and_sampling_fixes.cpp
  blocking_sphere_report_fixes.cpp
  main.cpp)

# Only the structural analysis and the three kits below it. What the engine can hand it is tested from
# raspakit-tests, where the adapter that translates a framework and a force field lives; keeping raspakit off
# this target is what makes a wrong-way import here fail to link rather than pass unnoticed.
raspa_target_link_libraries(unit_tests_structurekit)
target_link_libraries(unit_tests_structurekit PUBLIC
                      structurekit
                      GTest::gtest
                      GTest::gtest_main
                      GTest::gmock
                      GTest::gmock_main)

gtest_add_tests(TARGET unit_tests_structurekit TEST_SUFFIX .noArgs TEST_LIST noArgsTests)

if(BUILD_MAC_PACKAGE)
  install(CODE "execute_process(COMMAND
      codesign --force --options runtime --timestamp --sign \"Developer ID Application: David Dubbeldam (24U2ZRZ6SC)\"  
      \"tests/structurekit-tests/unit_tests_structurekit\")" COMPONENT unit_tests)
endif()

install(TARGETS unit_tests_structurekit DESTINATION share/raspa3/tests COMPONENT unit_tests)
