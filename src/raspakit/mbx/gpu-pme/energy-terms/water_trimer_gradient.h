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

/* Periodic triplets are imaged by native MBX. Each output row contains
 * [energy, 27 positive Cartesian derivatives, 9 row-major native MBX virial entries].
 * One workspace belongs to a single evaluation on the calling thread/device. The
 * granted batch size can be smaller than requested. Requesting zero probes the device.
 */
int raspa_gpu_water_trimer_workspace_create(unsigned int requested, unsigned int* capacity, void** workspace);
int raspa_gpu_water_trimer_workspace_eval(void* workspace, unsigned int count, const double* xyz, double* result);
void raspa_gpu_water_trimer_workspace_release(void* workspace);

#ifdef __cplusplus
}
#endif
