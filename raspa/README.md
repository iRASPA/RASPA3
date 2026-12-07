To install the native executable from this branch, follow the [Linux installation guide](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx-integration/INSTALLATION.md#optional-mbx-support).

<h1 align="center">
  <br>
  <a href="https://github.com/iRASPA/raspa3"><img src="https://avatars.githubusercontent.com/u/46400041?s=200&v=4" alt="iRASPA" width="200"></a>
  <br>
  RASPA3–MBX
  <br>
</h1>

<p align="center">This branch connects the RASPA3 molecular simulation package to the Paesani Lab’s MBX many-body potentials.</p>

<p align="center">
  <a href="https://github.com/iRASPA/raspa3/releases">
<img alt="GitHub Actions Workflow Status" src="https://img.shields.io/github/actions/workflow/status/iRASPA/RASPA3/create-release.yml">
  </a>
  <a href="https://github.com/iRASPA/raspa3/issues"><img alt="GitHub Issues or Pull Requests" src="https://img.shields.io/github/issues/iRASPA/raspa3">
</a>
 <a href="https://iRASPA.github.io/RASPA3"><img alt="Documentation" src="https://img.shields.io/badge/documentation-blue">
 </a>
 <a href="https://github.com/iRASPA/RASPA3/actions/workflows/unit-test.yml"><img alt="Unittests" src="https://github.com/iraspa/raspa3/actions/workflows/unit-test.yml/badge.svg">
 </a>
</p>

<a id="authors"></a>
<a id="contributors"></a>
<a id="citing-raspa3"></a>

[Authors](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx-integration/README.md#authors) · [Contributors](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx-integration/README.md#contributors) · [Citing RASPA3 and MBX](https://github.com/Chung-Research-Group/RASPA3-MBX/blob/mbx-integration/README.md#citing-raspa3-and-mbx)

# Running

```
cd examples/basic/1_mc_methane_in_box
./run
```

# Implemented so far
- rigid molecules and rigid framework
- multiple systems, box or framework
- grand canonical ensemble (CBMC, CFCMC, and CB/CFCMC)
- Gibbs ensemble (CBMC, CFCMC, and CB/CFCMC)
- Monte Carlo NPT ensemble
- transition matrix Monte Carlo
- Molecular Dynamics NVT ensemble (Nose-Hoover thermostat)
- binary restart
- blocking pockets
- PDB-movies, energy histograms, number of molecule histograms
- RDF, MSD-order-N, VACF, density grids (cube files)
- charge equilibration
- MC/MD hybrid move
- tail-corrections for CFCMC
- grids for rigid frameworks
- writing and reading restart-files
- external field interpolation grids

# Experimental
- flexible molecules (CBMC)
- partial insertion move

# Todo-list
- flexible molecules (MD)
- zeo++-type calculations
- flexible frameworks
- reaction ensemble
- identity change
- polarization
- cell-lists for rigid frameworks
- partial molar volumes
- partial molar enthalpies/volumes
- optimization
- elastic constants
- HDF5 property writing
