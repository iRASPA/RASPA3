/*
 @licstart  The following is the entire license notice for the JavaScript code in this file.

 The MIT License (MIT)

 Copyright (C) 1997-2020 by Dimitri van Heesch

 Permission is hereby granted, free of charge, to any person obtaining a copy of this software
 and associated documentation files (the "Software"), to deal in the Software without restriction,
 including without limitation the rights to use, copy, modify, merge, publish, distribute,
 sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in all copies or
 substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING
 BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
 DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

 @licend  The above is the entire license notice for the JavaScript code in this file
*/
var NAVTREE =
[
  [ "RASPA3", "index.html", [
    [ "Modules", "modules.html", [
      [ "Modules List", "modules.html", "modules_dup" ]
    ] ],
    [ "Namespaces", "namespaces.html", [
      [ "Namespace List", "namespaces.html", "namespaces_dup" ],
      [ "Namespace Members", "namespacemembers.html", [
        [ "All", "namespacemembers.html", null ],
        [ "Functions", "namespacemembers_func.html", null ]
      ] ]
    ] ],
    [ "Concept List", "concepts.html", "concepts" ],
    [ "Classes", "annotated.html", [
      [ "Class List", "annotated.html", "annotated_dup" ],
      [ "Class Index", "classes.html", null ],
      [ "Class Hierarchy", "hierarchy.html", "hierarchy" ],
      [ "Class Members", "functions.html", [
        [ "All", "functions.html", "functions_dup" ],
        [ "Functions", "functions_func.html", "functions_func" ],
        [ "Variables", "functions_vars.html", "functions_vars" ],
        [ "Typedefs", "functions_type.html", null ],
        [ "Enumerations", "functions_enum.html", null ],
        [ "Enumerator", "functions_eval.html", null ],
        [ "Related Symbols", "functions_rela.html", null ]
      ] ]
    ] ],
    [ "Files", "files.html", [
      [ "File List", "files.html", "files_dup" ]
    ] ],
    [ "User Manual", "md_docs_2manual.html", [
      [ "Manual", "manual_main.html", null ],
      [ "Units", "units.html", null ],
      [ "Installing", "installing.html", [
        [ "Installing using Conda", "installing_using_conda.html", null ],
        [ "Installing pre-Compiled Packages", "installing_binary_packages.html", null ],
        [ "Installing from Source", "installing_from_source.html", null ]
      ] ],
      [ "Running", "running.html", null ],
      [ "Commands", "commands.html", null ],
      [ "Potentials", "potentials.html", [
        [ "Dispersion and repulsion", "potential_dispersion.html", [
          [ "Available forms", "potential_dispersion.html#potential-dispersion-forms", null ],
          [ "Mixing rules", "potential_dispersion.html#potential-dispersion-mixing", null ],
          [ "The cutoff", "potential_dispersion.html#potential-dispersion-cutoff", null ],
          [ "Tail corrections", "potential_dispersion.html#potential-dispersion-tail", null ]
        ] ],
        [ "Electrostatics", "potential_electrostatics.html", [
          [ "Where the charges and the method are defined", "potential_electrostatics.html#electrostatics-input", null ],
          [ "The problem with a cutoff", "potential_electrostatics.html#electrostatics-problem", null ],
          [ "The Ewald summation", "potential_electrostatics.html#electrostatics-ewald", null ],
          [ "How the terms are evaluated", "potential_electrostatics.html#electrostatics-terms", null ],
          [ "Accuracy and cost", "potential_electrostatics.html#electrostatics-accuracy", null ],
          [ "Monte Carlo: energy differences", "potential_electrostatics.html#electrostatics-monte-carlo", null ],
          [ "Forces and pressure", "potential_electrostatics.html#electrostatics-forces", null ],
          [ "A box with a net charge", "potential_electrostatics.html#electrostatics-net-charge", null ],
          [ "Fractional molecules", "potential_electrostatics.html#electrostatics-fractional", null ],
          [ "The particle-mesh method", "potential_electrostatics.html#electrostatics-pme", null ],
          [ "The other methods", "potential_electrostatics.html#electrostatics-other-methods", null ]
        ] ],
        [ "Polarization", "potential_polarization.html", null ],
        [ "Non-bonded interactions within a molecule", "potential_intramolecular_nonbonded.html", null ],
        [ "Bonds", "potential_bonds.html", null ],
        [ "Urey-Bradley", "potential_urey_bradley.html", null ],
        [ "Bends", "potential_bends.html", null ],
        [ "Inversion bends", "potential_inversion_bends.html", null ],
        [ "Torsions", "potential_torsions.html", [
          [ "Improper torsions", "potential_torsions.html#potential-torsions-improper", null ]
        ] ],
        [ "Cross terms", "potential_cross_terms.html", null ],
        [ "Correction maps (CMAP)", "potential_cmap.html", null ],
        [ "External fields", "potential_external_fields.html", null ]
      ] ],
      [ "Monte Carlo moves", "mc_moves.html", null ],
      [ "Drivers", "drivers.html", [
        [ "Monte Carlo", "driver_monte_carlo.html", null ],
        [ "Molecular dynamics", "driver_molecular_dynamics.html", null ],
        [ "Spatial-decomposition molecular dynamics", "driver_molecular_dynamics_spatial_decomposition.html", null ],
        [ "Minimization", "driver_minimization.html", null ],
        [ "Parallel tempering", "driver_parallel_tempering.html", null ],
        [ "Replica-exchange molecular dynamics", "driver_parallel_tempering_molecular_dynamics.html", null ],
        [ "Hyper-parallel tempering", "driver_hyper_parallel_tempering.html", null ],
        [ "Histogram reweighting (WHAM)", "driver_reweighted_histogram.html", null ],
        [ "Transition-matrix Monte Carlo", "driver_transition_matrix.html", null ],
        [ "Parallel transition-matrix Monte Carlo", "driver_parallel_tmmc.html", null ],
        [ "Thermodynamic integration", "driver_thermodynamic_integration.html", null ],
        [ "Parallel thermodynamic integration", "driver_parallel_thermodynamic_integration.html", null ],
        [ "dcTST: the free-energy profile", "driver_dctst_free_energy.html", null ],
        [ "dcTST: the transmission coefficient", "driver_dctst.html", null ],
        [ "Nonlocal density functional theory", "driver_nldft.html", null ],
        [ "Polymerization", "driver_polymerization.html", null ]
      ] ],
      [ "Properties", "properties.html", [
        [ "How properties are sampled", "properties.html#how-properties-are-sampled", null ],
        [ "Overview", "properties.html#property-overview", null ],
        [ "Thermodynamic averages", "properties.html#thermodynamic-averages", [
          [ "Energies", "properties.html#property-energies", null ],
          [ "Temperature", "properties.html#property-temperature", null ],
          [ "Pressure", "properties.html#property-pressure", null ],
          [ "Simulation box, volume and density", "properties.html#property-box", null ],
          [ "Loading", "properties.html#property-loading", null ],
          [ "Enthalpy of adsorption", "properties.html#property-enthalpy", null ],
          [ "Partial molar properties", "properties.html#property-partial-molar", null ]
        ] ],
        [ "Chemical potential and free energy", "properties.html#chemical-potential-and-free-energy", [
          [ "Rosenbluth weight, Henry coefficient and chemical potential", "properties.html#property-widom", null ],
          [ "The \\f$\\lambda\\f$ histogram", "properties.html#property-lambda-histogram", null ],
          [ "The derivative \\f$\\partial U/\\partial\\lambda\\f$", "properties.html#property-dudlambda", null ],
          [ "The macrostate distribution", "properties.html#property-lnpi", null ],
          [ "Reweighted isotherms, coexistence and BET area", "properties.html#property-isotherms", null ],
          [ "Free-energy profile and transmission coefficient", "properties.html#property-dctst", null ]
        ] ],
        [ "Distributions", "properties.html#distributions", [
          [ "Histogram of the energy", "properties.html#property-energy-histogram", null ],
          [ "Histogram of the number of molecules", "properties.html#property-number-histogram", null ],
          [ "Density grids", "properties.html#property-density-grid", null ],
          [ "Radial distribution function, conventional", "properties.html#property-conventional-rdf", null ],
          [ "Radial distribution function, force-based", "properties.html#property-rdf", null ]
        ] ],
        [ "Evolution during the run", "properties.html#evolution-during-the-run", null ],
        [ "Dynamics", "properties.html#dynamics", [
          [ "Mean-squared displacement", "properties.html#property-msd", null ],
          [ "Velocity autocorrelation function", "properties.html#property-vacf", null ]
        ] ],
        [ "Conformation of molecules", "properties.html#conformation-of-molecules", [
          [ "Bond, bend and torsion histograms", "properties.html#property-molecule-properties", null ],
          [ "Shape: the gyration tensor", "properties.html#property-molecule-shape", null ],
          [ "Backbone: chain statistics", "properties.html#property-molecule-backbone", null ],
          [ "End-to-end autocorrelation and relaxation time", "properties.html#property-end-to-end-acf", null ]
        ] ],
        [ "Mechanical properties", "properties.html#mechanical-properties", [
          [ "Elastic constants from fluctuations", "properties.html#property-elastic-fluctuation", null ],
          [ "Elastic constants, normal modes and phonons at a minimum", "properties.html#property-minimization", null ]
        ] ],
        [ "Reaction kinetics", "properties.html#reaction-kinetics", [
          [ "Radical waiting times", "properties.html#property-radical-waiting-times", null ],
          [ "Chains per chain length", "properties.html#property-polymer-chains", null ]
        ] ],
        [ "Configurations", "properties.html#configurations", null ]
      ] ],
      [ "Polymers", "polymers.html", [
        [ "Chains as molecules", "polymers.html#polymers-chains", [
          [ "Moves for chains", "polymers.html#polymers-chain-moves", null ]
        ] ],
        [ "The overlay", "polymers.html#polymers-overlay", null ],
        [ "Reversible cross-links", "polymers.html#polymers-cross-links", [
          [ "The topology moves", "polymers.html#polymers-topology-moves", null ],
          [ "The table", "polymers.html#polymers-cross-link-table", null ]
        ] ],
        [ "Polymerization", "polymers.html#polymers-polymerization", [
          [ "The polymer overlay", "polymers.html#polymers-link-table", null ],
          [ "The reaction input, with HDDA as example", "polymers.html#polymers-reaction-input", [
            [ "6. Stereocentres", "polymers.html#polymers-stereo", null ]
          ] ]
        ] ]
      ] ],
      [ "Examples", "examples.html", [
        [ "Examples Basic", "examples_basic.html", null ],
        [ "Examples Non-Basic", "examples_nonbasic.html", null ],
        [ "Examples Advanced", "examples_advanced.html", null ],
        [ "Examples Parallel", "examples_parallel.html", null ],
        [ "Examples Auxillary", "examples_auxillary.html", null ],
        [ "Examples Reduced Units", "examples_reduced_units.html", null ],
        [ "Examples Density Grids", "examples_density_grids.html", null ],
        [ "Examples External Fields", "examples_external_fields.html", null ],
        [ "Examples Polymers", "examples_polymers.html", null ]
      ] ],
      [ "Restart Files", "restart.html", null ],
      [ "FAQ", "FAQ.html", null ],
      [ "Appendix: Structure of the RASPA Code", "structure.html", null ]
    ] ],
    [ "Raspalib (python)", "raspalib/html/index.html", null ]
  ] ]
];

var NAVTREEINDEX =
[
"FAQ.html",
"classWorkerTeam.html#addc3b0ce3f012de07d833fddb4df841d",
"module_lammps__io.html",
"polymers.html",
"structBlockErrorEstimation.html#a604ec67e8b389efa7f3713f080884ffd",
"structCIFReader.html#a3eeeebdb01e1475397f2c7ac7d3f3030",
"structComponent.html#a1a9a1e06b114f792cd330cd79eec87d0",
"structComponent.html#af326abc92f85ca065503780086cb5293",
"structDcTSTFreeEnergySettings.html#a57ca35624766e25fcfec1bb86e105f2d",
"structDcTSTWham_1_1Result.html#aaa77cf8de9bd55a28e7729bdd7c52707",
"structDynamicallyCorrectedTSTFreeEnergy_1_1ProfileResult.html#ab67f22c822c90e4d1ea0d1d0da9af8ee",
"structEwaldStructureFactor.html#ac3143c493e7ea7fd4a114f59fb5bf081",
"structFragmentGraph.html#a5f734251741f561fa1a735b22f07e8e0",
"structHyperParallelTempering.html#ae511ced2be86204c0eb26615b0131e6c",
"structIntraMolecularExclusions.html#a18058639fa92bf33561378c80ce5f22c",
"structMCMoveStatistics.html#add1edf83918f5d133ae98a47fb905176",
"structMonteCarlo.html#a1c99c1db9cb967c29eb65df31a2020e8",
"structMove.html#a1ec41d2fd28d45c027acf0dda9d06c73a6242ad49b79ed169ec0ff914d0ce5666",
"structParallelTMMC.html#a38cca45cc2f68aafabe34517db0b81d8",
"structParallelTemperingMolecularDynamics.html#a3133fef3ad9da7678822fca2bb482749",
"structPhononPathNode.html#a5b1c044d650c77a5ad4f8ec36bcdccd3",
"structPolymerization.html#a2ca57fff461c3916f633bea0d6f4b8c9",
"structPropertyGibbsWidom.html#afb965e1c370becd97b3cfc3ed61609fe",
"structPropertyPolymerChains_1_1Key.html",
"structReplicaRoundTrips.html",
"structReweightedIsothermPoint.html#aa5e26199a499f7339df085d8d44001c3",
"structSpatialDecompositionSettings.html#a324027c67e8b8bb59648a055e7421717",
"structSystem.html#ab17e4436cc7d4ba345b4d5589c3ce3fb",
"structTorsionPotential.html#a7cf5cb73e440e8ab2a3872d3e9dc6247"
];

var SYNCONMSG = 'click to disable panel synchronisation';
var SYNCOFFMSG = 'click to enable panel synchronisation';