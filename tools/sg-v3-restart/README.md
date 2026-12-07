# Import an SG equilibration checkpoint

The two commands below migrate a binary checkpoint written by the SG RASPA–MBX executable at commit `95a92a7d` into the ordinary Monte Carlo driver in this branch. The migration covers one fixed framework and one rigid `co2` component using translation, rotation, CBMC reinsertion and CBMC insertion/deletion. It supports checkpoints saved during equilibration. Production statistics and pending production blocks from the SG format need a separate conversion. A native checkpoint from this branch, including a pending production block, uses the normal `RestartFromBinaryFile` path.

## Build the exporter

Use the same Linux architecture, compiler, C++ module configuration, MBX library and release/debug serialization settings as the SG writer. The helper links the exporter against the pinned build's existing module files and libraries. Run it with a completed CMake/Ninja build of `raspa3` at the SG commit.

```sh
python3 tools/sg-v3-restart/build_exporter.py /path/to/95a92a7d-build /path/to/raspa3-legacy-export
```

## Convert a copy

1. Copy a specific SG `restart_data.bin` to a working directory and retain its checksum. Give the converter access to the original MBX JSON at the absolute path stored in the checkpoint. A read-only container bind mount at that path also works. The exporter validates the selected file using the SG writer's checksum and evaluates its full endpoint energy with those settings.
2. In a copy of the original simulation directory containing `simulation.json`, framework, force field, component, MBX settings and any input coordinate restart referenced there, run the two commands below. Both outputs must be new. The second command uses the integrated MBX-enabled executable.

```sh
/path/to/raspa3-legacy-export /path/to/copied/restart_data.bin /path/to/sg-exchange.json
/path/to/integrated/raspa3 --import-sg-checkpoint /path/to/sg-exchange.json /path/to/converted
```

3. To resume, use `converted/restart_data.bin` as the binary restart in a new working copy of the matching simulation inputs. Set `"RestartFromBinaryFile": true` in that working copy and run the integrated `raspa3` there. Keep previous output logs with the original calculation. The SG archive does not contain its output JSON header.

## State and chronological position

The exchange carries coordinates, molecular orientations and dynamics, MC move counters, adaptive move sizes, timing totals, block-error and occupancy bookkeeping, and the optional per-cycle molecule-count history. The native importer checks the host and guest definitions, force-field parameters, MBX settings, endpoint energy and its MBX components. It reads back the new binary before publishing it. A saved equilibration cycle `k` resumes at `k + 1`. If the checkpoint falls in the second half of equilibration, reconstruction of the new driver's production-cycle length requires the complete per-cycle occupation history from that interval.

The legacy RNG serializer stored the seed and the distribution-call count. The exporter transfers the engine state reconstructed by the pinned SG reader. This establishes the old **restart** RNG position. The old file does not encode enough information to prove equality to the uninterrupted random sequence. Upstream move implementations may subsequently draw random numbers differently. The integrated driver's status-report counters use the imported totals as their first reporting baseline.

The integrated driver uses the current input's dual-cutoff proposal and numerical Rosenbluth floor. The importer prints both the archived and active settings so this transition can be recorded. The block length, move probabilities, thermodynamic state, and endpoint Hamiltonian are checked separately. When the ordinary RASPA reciprocal-space grid is automatic, the importer records any change in the derived wave vectors and retains the current grid for RASPA cache and pressure diagnostics. MBX computes its own permanent and induced energies with its checked PME settings. The conversion itself makes no MC moves.

The SG writer used a separate Boltzmann constant of 1.380650324e-23 J/K. Official RASPA3 now derives it from its gas constant and Avogadro constant. The importer compares inverse temperatures in 1/K and resumes equilibration at the same input temperature using the current engine. At 298 K the new internal inverse temperature is about 0.887 ppm higher. The molar energy and kelvin conversion factors are unchanged in these two revisions.
