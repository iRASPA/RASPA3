# Energy-biased insertions & flexible-framework MBX support

Energy-biased insertion pretabulates an orientation-averaged host–guest Boltzmann map over a rigid unit cell (or a live flexible supercell in fractional coordinates) and draws trial starting-bead positions from that distribution in $O(1)$ time using Walker's alias method (Snurr, Bell, and Theodorou, *J. Phys. Chem.* **1993**, 97, 13742; Murthi and Snurr, *Langmuir* **2004**, 20, 2489).

In `RASPA3-MBX`, energy-biased sampling steers trial molecules away from overlapping framework walls and unproductive mid-pore voids before triggering expensive many-body MBX evaluations, while exact positional importance weights $\bar{\rho}/\rho(\mathbf{s}_1)$ preserve unbiased Widom estimators ($K_H$, $\mu^{\mathrm{ex}}$, $Q_{\mathrm{st}}^0$) and super-detailed balance across `SwapCBMC`, `Reinsertion`, conventional `Swap`, two-stage `MBXDelayedAcceptance`, nested polarization blocks (`MBXCBMCBlockLength`), `TMMC`, and **live flexible frameworks (`FrameworkType: "Flexible"` + `HybridMCProbability`)**.

## `simulation.json` options

Configure energy biasing in `Systems[]` (with optional per-species overrides in `Components[]`):

```json
{
  "SimulationType": "MonteCarlo",
  "NumberOfProductionCycles": 1000,
  "ForceField": ".",
  "Systems": [
    {
      "Type": "Framework",
      "Name": "IRMOF-1",
      "FrameworkDefinition": "framework",
      "FrameworkType": "Flexible",
      "NumberOfUnitCells": [1, 1, 1],
      "UseChargesFrom": "PseudoAtoms",
      "ExternalTemperature": 298.0,
      "ExternalPressure": 10000.0,
      "ChargeMethod": "Ewald",
      "UseMBX": true,
      "MBXSettingsFile": "mbx.json",
      "HybridMCProbability": 0.02,
      "HybridMCMoveNumberOfSteps": 20,
      "TimeStep": 0.0005,
      "UseEnergyBias": true,
      "EnergyBiasMode": "Auto",
      "EnergyBiasRebuildEvery": 25,
      "EnergyBiasRebuildDrift": 0.35
    }
  ],
  "Components": [
    {
      "Name": "co2",
      "MoleculeDefinition": ".",
      "FugacityCoefficient": 1.0,
      "UseEnergyBias": true,
      "TranslationProbability": 1.0,
      "RotationProbability": 1.0,
      "SwapProbability": 4.0,
      "ReinsertionProbability": 1.0,
      "CreateNumberOfMolecules": 0
    }
  ]
}
```

### `Systems[]` keys

| Key | Default | Description |
| :--- | :--- | :--- |
| `UseEnergyBias` | `false` | Enable pretabulated 3D energy-biased position proposals for guest components in this framework. |
| `EnergyBiasMode` | `"Auto"` | Probe Hamiltonian used to build the bias map:<br>• `"Auto"`: selects `"MBX"` when `UseMBX` is `true`, and `"Classical"` otherwise.<br>• `"Classical"` (**Mode A**): orientation-averaged whole-molecule (or rigid root-fragment) classical VDW + Ewald electrostatics.<br>• `"MBX"` / `"MBXDirectPolarization"` (**Mode B**): classical VDW overlap screen + 1-guest MBX permanent PME electrostatics, direct polarization ($E_{\mathrm{dir}}$), and MBX dispersion, accelerated via precomputed per-orientation 1-monomer self terms/dipoles and trilinear interpolation of a 3D cell-list-tabulated host $(\phi_{\mathrm{host}}, \mathbf{E}_{\mathrm{host}})$ mesh (self-verified against `MBXEngine::energy` with automatic exact fallback).<br>• `"MBXFull"`: classical VDW overlap screen + full 1-guest MBX evaluation (including intramolecular mutual induction). |
| `EnergyBiasSpacing` | `0.25` / `0.40` (rigid)<br>`0.32` / `0.50` (flexible) | Target voxel spacing in Å (`Classical` / `MBX`) when `EnergyBiasGridSize` is omitted. |
| `EnergyBiasGridSize` | omitted | Explicit voxel counts `[Nx, Ny, Nz]`; overrides `EnergyBiasSpacing`. |
| `EnergyBiasOrientations` | `0` (auto) | Deterministic quasi-uniform probe orientations per voxel (`0` selects `1` for single-site probes, `12` Fibonacci-sphere axes for linear molecules, and `16` Super-Fibonacci $SO(3)$ rotations for non-linear polyatomic probes). |
| `EnergyBiasTempering` | `1.0` (rigid)<br>`0.5` (flexible) | Inverse-temperature scaling $\alpha \in (0, 1]$ applied when tabulating $\rho_v$ ($\beta_{\mathrm{bias}} = \alpha \beta$). On flexible frameworks, the softened `0.5` default prevents importance-weight spikes as linkers vibrate thermally between rebuilds. |
| `EnergyBiasFloor` | `1e-6` | Strict positive floor fraction ($\rho_v \ge \text{floor} \times \bar{\rho}_{\mathrm{env}}$) guaranteeing non-zero deletion probabilities and ergodicity everywhere in the cell. |
| `EnergyBiasEnvelope` | `true` | Apply a periodic $3 \times 3 \times 3$ local neighbor envelope ($0.5\,\rho_v + 0.5\max_{u\in\mathcal{N}_{27}(v)}\rho_u$) to prevent importance-weight spikes in voxels straddling steep repulsive walls. |
| `EnergyBiasRebuildEvery` | `25` | Accepted framework/volume moves (`HybridMC`, `VolumeChange`, `AnisotropicVolumeChange`) between rebuilds of the supercell bias grid during initialization and equilibration (`0` keeps the startup grid for the whole run: no periodic, volume or drift rebuilds and no rebuild at the start of production). At the start of production the grid is rebuilt once from the equilibrated host and then kept fixed. Only `1` continues during production: the grid is then rebuilt at every accepted move and is a function of the current host. Ignored on static rigid frameworks where framework moves do not occur. Adaptive rebuilds need a driver with unsampled initialization/equilibration stages (`MonteCarlo`, `MonteCarloTransitionMatrix`); every other driver (parallel tempering, reweighted histograms, parallel TMMC, ...) keeps the startup grid unless the value is `1`. |
| `EnergyBiasRebuildDrift` | `0.35` | RMS displacement threshold in Å for mobile framework atoms that triggers an immediate grid rebuild even before `EnergyBiasRebuildEvery` moves (e.g., sudden gate-opening or linker swing; `0` disables drift-triggered rebuilds). Used during initialization and equilibration only, and not with `EnergyBiasRebuildEvery: 0`. |

### `Components[]` keys

| Key | Default | Description |
| :--- | :--- | :--- |
| `UseEnergyBias` | inherits `Systems[].UseEnergyBias` | Enable or disable energy-biased insertions for an individual guest component in a mixture. |

## Flexible frameworks (`FrameworkType: "Flexible"` / mixed fixed–flexible)

Both **Classical FF** and **MBX (`UseMBX: true`)** support live flexible frameworks sampled via `HybridMC`:

1. **Flexible-Framework + MBX Hamiltonian (`UseMBX: true`):**
   - Intra-framework bonded terms (bonds, bends, torsions, improper torsions) and intra-framework non-bonded VDW + Ewald Coulomb (including 1-2, 1-3, and 1-4 framework exclusions) are evaluated by RASPA's framework force field.
   - Host–guest VDW is evaluated by RASPA's framework–molecule VDW kernel.
   - Host–guest and guest–guest permanent PME electrostatics, many-body Thole induction, dispersion, and short-range PIP terms are evaluated by MBX, with `mbxFrameworkPermanentEnergy` (`bareHostEnergy`) automatically refreshed whenever mobile framework atoms move so unexcluded MBX host–host point-charge sums never double-count RASPA's framework electrostatics.
   - `HybridMC` integrates short symplectic Velocity Verlet NVE proposals under the conservative classical force field (exact Newton action–reaction on mobile linkers and guests) and applies the exact Metropolis acceptance criterion $\min(1, \exp(-\beta \Delta H_{\mathrm{MBX+fw}}))$ on the full Hamiltonian.
2. **Flexible-Host Zero-Loading Heat of Adsorption ($Q_{\mathrm{st}}^0$):**
   - `ComputeZeroLoadingHeatOfAdsorption: true` on a flexible framework includes the exact Vlugt–Snurr host reorganization energy ($\langle W(\Delta U_{\mathrm{ads}} + U_{\mathrm{fw}})\rangle_0 / \langle W \rangle_0 - \langle U_{\mathrm{fw}}\rangle_0$).
3. **Bias Grids on a Moving Host:**
   - For a given grid, every guest GCMC kernel preserves $\pi(\mathbf{r}_{\mathrm{guest}}, N \mid \mathbf{R}_{\mathrm{fw}})$: proposals are mapped in live supercell fractional coordinates $\mathbf{s} = \mathbf{h}^{-1}\mathbf{r} \in [0,1)^3$ and the importance weight of the grid in use enters the acceptance rule.
   - A grid rebuilt only now and then is a function of an earlier host. Which grid is in use is then correlated with the guests through the host they shared, and a state-dependent choice among exact kernels does not guarantee the joint distribution $\pi(\mathbf{R}_{\mathrm{fw}}, \mathbf{r}_{\mathrm{guest}}, N)$. Periodic and drift-triggered rebuilds are therefore limited to initialization and equilibration.
   - During production the grid is either fixed (rebuilt once at the start of production) or, with `EnergyBiasRebuildEvery: 1`, rebuilt at every accepted host move so that it depends on the current host only. Both choices keep the sampled distribution. A grid that follows the host also does so when the host is exchanged with that of another replica (reweighted histograms, parallel TMMC): it goes with the host between replicas of one temperature and is rebuilt otherwise. A fixed grid costs acceptance when the host drifts far from its shape at the start of production.
