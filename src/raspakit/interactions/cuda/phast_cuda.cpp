#include "phast_cuda.h"

#include <cublas_v2.h>
#include <cuda_runtime_api.h>
#include <cusolverDn.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
void check(int status, const char* operation)
{
  if (status != 0)
    throw std::runtime_error(std::string("PHAST CUDA: ") + operation + " failed, code " + std::to_string(status));
}

template <class T>
struct Buffer
{
  T* data = nullptr;
  std::size_t capacity = 0;

  Buffer() = default;
  Buffer(const Buffer&) = delete;
  Buffer& operator=(const Buffer&) = delete;
  ~Buffer()
  {
    int currentDevice = 0;
    if (data && cudaGetDevice(&currentDevice) == cudaSuccess) cudaFree(data);
  }

  T* reserve(std::size_t n)
  {
    if (n > capacity)
    {
      if (n > std::numeric_limits<std::size_t>::max() / sizeof(T)) throw std::length_error("PHAST CUDA allocation");
      if (data) check(cudaFree(data), "cudaFree");
      data = nullptr;
      capacity = 0;
      check(cudaMalloc(reinterpret_cast<void**>(&data), n * sizeof(T)), "cudaMalloc");
      capacity = n;
    }
    return data;
  }

  void upload(const T* host, std::size_t n)
  {
    check(cudaMemcpy(reserve(n), host, n * sizeof(T), cudaMemcpyHostToDevice), "upload");
  }

  void download(T* host, std::size_t n)
  {
    check(cudaMemcpy(host, data, n * sizeof(T), cudaMemcpyDeviceToHost), "download");
  }
};

struct State
{
  int device{};
  cublasHandle_t blas{};
  cusolverDnHandle_t solver{};
  Buffer<double> host[2], a, values, work, scratch, result, weights;
  Buffer<int> info;
  int dimension[2]{};

  State()
  {
    check(cudaGetDevice(&device), "cudaGetDevice");
    check(cublasCreate(&blas), "cublasCreate");
    auto status = cusolverDnCreate(&solver);
    if (status != CUSOLVER_STATUS_SUCCESS) cublasDestroy(blas);
    check(status, "cusolverDnCreate");
  }
  ~State()
  {
    int currentDevice = 0;
    if (cudaGetDevice(&currentDevice) == cudaSuccess)
    {
      cusolverDnDestroy(solver);
      cublasDestroy(blas);
    }
  }
};

State& context()
{
  static thread_local State s;
  int device;
  check(cudaGetDevice(&device), "cudaGetDevice");
  if (s.device != device) throw std::runtime_error("PHAST CUDA: device changed within a thread");
  return s;
}

constexpr double one = 1.0, zero = 0.0;
}  // namespace

void phast_cuda_initialize() { (void)context(); }

// Return the eigenvalues, and with 'wantVectors' the eigenvectors. For strain, also return the lower triangle
// of A^(-1/2) = (U lambda^(-1/4)) (U lambda^(-1/4))^T.
// An eigensolver that does not converge reports a positive 'info'. That was thrown like a failure of the device,
// while the LAPACK path hands it to its caller, which rejects a trial move with such a matrix and stops only for
// a state that has to be evaluated: a run that went on with the CPU stopped on the GPU. It is returned now, and
// what throws is a failure of the library or an argument that it refuses (a negative 'info'). The eigenvectors
// were also computed and copied back for every matrix, n^2 numbers that only the host spectrum and the strain use.
int phast_cuda_spectrum(int n, double* a, double* lambda, double* inverseRoot, bool wantVectors)
{
  auto& s = context();
  const std::size_t nn = static_cast<std::size_t>(n) * n;
  const bool vectors = wantVectors || inverseRoot;
  const cusolverEigMode_t mode = vectors ? CUSOLVER_EIG_MODE_VECTOR : CUSOLVER_EIG_MODE_NOVECTOR;
  s.a.upload(a, nn);
  s.values.reserve(n);
  int count = 0;
  check(cusolverDnDsyevd_bufferSize(s.solver, mode, CUBLAS_FILL_MODE_LOWER, n, s.a.data, n, s.values.data, &count),
        "Dsyevd workspace");
  check(cusolverDnDsyevd(s.solver, mode, CUBLAS_FILL_MODE_LOWER, n, s.a.data, n, s.values.data,
                         s.work.reserve(count), count, s.info.reserve(1)),
        "Dsyevd");
  int info;
  s.info.download(&info, 1);
  if (info < 0) check(info, "Dsyevd info");
  if (info > 0) return info;
  s.values.download(lambda, n);
  if (vectors) s.a.download(a, nn);
  if (!inverseRoot || !(lambda[0] > 0.0)) return 0;
  std::vector<double> scale(n);
  for (int i = 0; i < n; ++i) scale[i] = 1.0 / std::sqrt(std::sqrt(lambda[i]));
  s.values.upload(scale.data(), n);
  check(cublasDdgmm(s.blas, CUBLAS_SIDE_RIGHT, n, n, s.a.data, n, s.values.data, 1, s.scratch.reserve(nn), n),
        "Dsyevd column scaling");
  check(cublasDsyrk(s.blas, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N, n, n, &one, s.scratch.data, n, &zero,
                    s.result.reserve(nn), n),
        "Dsyrk inverse root");
  s.result.download(inverseRoot, nn);
  return 0;
}

void phast_cuda_set_host(int n, const double* projection, bool induction)
{
  auto& s = context();
  s.dimension[induction] = 0;
  s.host[induction].upload(projection, static_cast<std::size_t>(n) * n);
  s.dimension[induction] = n;
}

// Apply the resident host transform to the three columns of a new/moved atom.
void phast_cuda_project(int n, const double* b, double* out, bool induction)
{
  auto& s = context();
  if (n != s.dimension[induction]) throw std::runtime_error("PHAST CUDA: stale host projection");
  s.scratch.upload(b, 3ULL * n);
  check(cublasDgemm(s.blas, induction ? CUBLAS_OP_N : CUBLAS_OP_T, CUBLAS_OP_N, n, 3, n, &one, s.host[induction].data,
                    n, s.scratch.data, n, &zero, s.result.reserve(3ULL * n), n),
        "Dgemm host projection");
  s.result.download(out, 3ULL * n);
}

void phast_cuda_set_weights(int h, int nq, const double* weights)
{
  context().weights.upload(weights, static_cast<std::size_t>(h) * nq);
}

// P^T diag(1/(lambda_H + u^2)) P_new at all quadrature nodes in a single GEMM.
// P_new is always the last triplet. All weights are column-major [host mode, node].
void phast_cuda_screen(int h, int n, int nq, const double* projected, double* out)
{
  auto& s = context();
  const auto hq = static_cast<std::size_t>(h) * nq;
  const auto hn = static_cast<std::size_t>(h) * n;
  const auto size = 3ULL * n * nq;
  s.a.upload(projected, hn);
  if (h != s.dimension[false] || hq > s.weights.capacity || n < 3)
    throw std::runtime_error("PHAST CUDA: invalid screened-coupling dimensions");
  s.scratch.reserve(3 * hq);
  for (int k = 0; k < 3; ++k)
    check(cublasDdgmm(s.blas, CUBLAS_SIDE_LEFT, h, nq, s.weights.data, h,
                      s.a.data + hn - (3 - k) * static_cast<std::size_t>(h), 1, s.scratch.data + k * hq, h),
          "Ddgmm frequency weights");
  check(cublasDgemm(s.blas, CUBLAS_OP_T, CUBLAS_OP_N, n, 3 * nq, h, &one, s.a.data, h, s.scratch.data, h, &zero,
                    s.result.reserve(size), n),
        "Dgemm screened coupling");
  s.result.download(out, size);
}
