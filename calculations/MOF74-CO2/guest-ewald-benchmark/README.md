# Guest Ewald block-GCMC benchmark

Compare the two inner-block electrostatic references for CO₂ in rigid Mg-MOF-74. Each run starts from the [example 9 snapshot](../../../examples/raspa3_mbx/9_gpu_co2_mg_mof74/) with 495 guests at 298 K and 100 kPa. It uses that example’s force field, PME meshes, GCMC move probabilities and 20-attempt blocks. All modes evaluate the mutually polarizable target at block endpoints.

| Inner-block reference | CPU | GPU reciprocal PME | GPU real and reciprocal electrostatics |
|---|---|---|---|
| MBX reference without mutual induction | `cpu` | `gpu-pme` | `gpu-full` |
| Incremental guest Ewald | `ge-cpu` | `ge-gpu-pme` | `ge-gpu-full` |

The full GPU modes also solve guest induced dipoles on the device at full-energy endpoints. The CPU supplies the cached framework field in every mode. The incremental guest Ewald updates run on the CPU. To compare all six modes, use one executable linked to the [MBX CUDA companion](../../../src/raspakit/mbx/gpu-pme/README.md).

## Run

From this directory on Linux:

```sh
sh prepare.sh
PARTITION=<gpu-partition> NODELIST=<node> RASPA3_EXECUTABLE=/path/to/raspa3 sh submit.sh
python3 analyze.py runs
```

Set `MODES` to select a subset, `THREADS` for Slurm cores per task (default 32), and `RUNS` for a fresh output directory. `GPU_GRES` defaults to `gpu:1` for GPU runs. All modes request an exclusive node by default. For local CPU runs, use `MODES="cpu ge-cpu" sh prepare.sh`, then `OMP_NUM_THREADS=4 RASPA3_EXECUTABLE=/path/to/raspa3 bash run_mode.slurm runs/cpu` and repeat for `runs/ge-cpu`.

The default four production cycles have exactly 495 attempted moves each (1,980 attempts, 99 complete blocks). `CYCLES` and `STEPS_PER_CYCLE` can change the window. Their product must be divisible by 20 because an unfinished block carries over into the next cycle. For a smoke test use `CYCLES=1 STEPS_PER_CYCLE=20`. Repeat with a fresh `RUNS` directory and `SEED` for an independent replicate.

## Output

The summary reports native production seconds, milliseconds per attempted move, outer block acceptance, and speedup relative to `cpu` within each matched run set. It verifies native move and block counts, guest Ewald activity and GPU activity for each requested route. Differing seeds, input models, initial coordinates, executables, hosts or thread counts prevent reporting a speedup.

`summary.json` retains the mean block-end loading (molecules per box) and total potential energy (kJ/mol of simulation boxes). The loading standard errors are listed by batch size when at least 16 batches remain. A short benchmark from one initial snapshot does not establish equilibrium or sampling efficiency. Term profiling defaults to off. Set `RASPA_MBX_TERM_TIMING=1` for all modes in a separate run set. With the profiling-enabled executable the JSON then includes per-model elapsed seconds and separate direct guest Ewald trial and endpoint timings; nested timers cannot be summed as independent costs.
