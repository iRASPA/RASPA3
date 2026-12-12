#pragma once

#ifdef __cplusplus
extern "C" {
#endif

/* One isolated flexible MB-pol water trimer. Input is 3 consecutive O,H,H
 * monomers in Cartesian angstroms. Outputs are its 3B energy (kcal/mol)
 * and positive Cartesian derivatives (kcal/mol/angstrom).
 * Returns 0 on success, 1 for invalid input, 2 for a CUDA error, and
 * 3 for an undefined energy/gradient. Outputs are written only on success.
 */
int raspa_gpu_water_trimer_energy_gradient(const double* xyz27, double* energy, double* gradient27);

#ifdef __cplusplus
}
#endif