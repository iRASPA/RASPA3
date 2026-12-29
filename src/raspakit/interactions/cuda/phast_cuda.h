#pragma once

// Host pointers, column major, double precision. Device workspaces are per thread.
// Keep the CUDA headers out of the molecular simulation modules.
extern "C"
{
  void phast_cuda_initialize();
  // Returns nought, or the positive 'info' of an eigensolver that did not converge (nothing is written then); every
  // other failure throws. The eigenvectors replace 'a' only with 'wantVectors' (or an 'inverseRoot').
  int phast_cuda_spectrum(int n, double* a, double* lambda, double* inverseRoot, bool wantVectors);
  void phast_cuda_set_host(int n, const double* projection, bool induction);
  void phast_cuda_project(int n, const double* b, double* out, bool induction);
  void phast_cuda_set_weights(int h, int nq, const double* weights);
  void phast_cuda_screen(int h, int n, int nq, const double* projected, double* out);
}
