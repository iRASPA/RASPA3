// Periodic MB-pol O,H,H dispersion. Called from reciprocal_dispersion.cu.
// Cartesian derivatives are dU/dr; the virial is -dU/d strain for an affine cell/coordinate change.
namespace water_dispersion_gradient
{
constexpr int order = 6, lanes = 128, nFields = 7;
constexpr double pi = 3.1415926535897932384626433832795029;
struct Box
{
  double h[9], inv[9], volume, alpha, cutoff, q[3];
  int dim[3];
};
struct Spline
{
  int first;
  double w[order], dw[order];
};
struct Influence
{
  double coefficient, stress, m[3];
};
struct Workspace
{
  Buffer<double> xyz, gradient, realGrid, moduli, realPartial, reciprocalPartial, sum;
  Buffer<cufftDoubleComplex> fftGrid;
  Buffer<Spline> axes;
  Buffer<Influence> influence;
  cufftHandle forward{}, inverse{};
  bool hasForward{}, hasInverse{};
  int device{};
  int dim[3]{};
  Box current{};
  bool coefficientsReady{};
  ~Workspace()
  {
    if (hasForward) cufftDestroy(forward);
    if (hasInverse) cufftDestroy(inverse);
  }
};

// A host thread may switch devices. Release the plan and its buffers on the device that owns them.
struct WorkspaceDeleter
{
  void operator()(Workspace* p) const noexcept
  {
    if (!p) return;
    int previous{};
    const bool changed = cudaGetDevice(&previous) == cudaSuccess && previous != p->device;
    if (changed) cudaSetDevice(p->device);
    delete p;
    if (changed) cudaSetDevice(previous);
  }
};
using WorkspacePtr = std::unique_ptr<Workspace, WorkspaceDeleter>;

__host__ __device__ inline Spline spline(double x)
{
  Spline s{};
  s.w[0] = 1.0 - x;
  s.w[1] = x;
  for (int n = 3; n <= order; ++n)
  {
    if (n == order)
    {
      s.dw[0] = -s.w[0];
      for (int j = 1; j < order - 1; ++j) s.dw[j] = s.w[j - 1] - s.w[j];
      s.dw[order - 1] = s.w[order - 2];
    }
    const double d = 1.0 / (n - 1);
    s.w[n - 1] = d * x * s.w[n - 2];
    for (int j = 1; j < n - 1; ++j) s.w[n - j - 1] = d * ((x + j) * s.w[n - j - 2] + (n - j - x) * s.w[n - j - 1]);
    s.w[0] *= d * (1.0 - x);
  }
  return s;
}

// Order-six discrete spline structure factors in the helPME mesh convention.
inline std::vector<double> inverseSplineModuli(const int dim[3])
{
  const Spline s = spline(0.0);
  std::vector<double> result;
  for (int d = 0; d < 3; ++d)
    for (int m = 0; m < dim[d]; ++m)
    {
      double re = 0.0, im = 0.0;
      for (int j = 0; j < order; ++j)
      {
        const double angle = (2.0 * pi / dim[d]) * (m * j);
        re += s.w[j] * std::cos(angle);
        im += s.w[j] * std::sin(angle);
      }
      result.push_back(1.0 / (re * re + im * im));
    }
  return result;
}

__device__ inline double reduce(double v)
{
  __shared__ double warp[lanes / 32];
  const int lane = threadIdx.x & 31, group = threadIdx.x / 32;
  for (int shift = 16; shift; shift /= 2) v += __shfl_down_sync(0xffffffffu, v, shift);
  if (lane == 0) warp[group] = v;
  __syncthreads();
  v = (group == 0 && lane < lanes / 32) ? warp[lane] : 0.0;
  if (group == 0)
    for (int shift = 16; shift; shift /= 2) v += __shfl_down_sync(0xffffffffu, v, shift);
  __syncthreads();
  return v;  // only thread zero consumes the block sum
}

__global__ void assign(const double* xyz, int sites, Box b, Spline* splines, double* rho)
{
  const int site = blockIdx.x;
  if (site >= sites) return;
  __shared__ Spline axes[3];
  if (threadIdx.x < 3)
  {
    const int d = threadIdx.x;
    double s = b.inv[d] * xyz[3 * site] + b.inv[d + 3] * xyz[3 * site + 1] + b.inv[d + 6] * xyz[3 * site + 2] -
               static_cast<double>(1.e-6f);
    s = (s - floor(s)) * b.dim[d];
    const int start = static_cast<int>(s);
    Spline a = spline(s - start);
    a.first = (start % b.dim[d] + b.dim[d]) % b.dim[d];
    axes[d] = a;
    splines[3 * site + d] = a;
  }
  __syncthreads();
  const double q = b.q[site % 3];
  for (int i = threadIdx.x; i < order * order * order; i += lanes)
  {
    const int x = i % order, y = i / order % order, z = i / (order * order);
    const int index = (((axes[2].first + z) % b.dim[2] * b.dim[1] + (axes[1].first + y) % b.dim[1]) * b.dim[0] +
                       (axes[0].first + x) % b.dim[0]);
    atomicAdd(rho + index, q * axes[0].w[x] * axes[1].w[y] * axes[2].w[z]);
  }
}

__device__ inline int signedMode(int k, int n) { return k < (n + 1) / 2 ? k : k - n; }

__global__ void prepareInfluence(Box b, const double* moduli, int count, Influence* result)
{
  const int index = blockIdx.x * lanes + threadIdx.x;
  if (index >= count) return;
  const int half = b.dim[0] / 2 + 1;
  const int x = index % half, y = index / half % b.dim[1], z = index / (half * b.dim[1]);
  Influence key{};
  if (index != 0)
  {
    const int m[3] = {signedMode(x, b.dim[0]), signedMode(y, b.dim[1]), signedMode(z, b.dim[2])};
    double k2 = 0.0;
    for (int j = 0; j < 3; ++j)
    {
      key.m[j] = b.inv[3 * j] * m[0] + b.inv[3 * j + 1] * m[1] + b.inv[3 * j + 2] * m[2];
      k2 += key.m[j] * key.m[j];
    }
    const double t = pi * pi * k2 / (b.alpha * b.alpha), r = sqrt(t), ex = exp(-t);
    const double gammaHalf = sqrt(pi) * erfc(r);
    const double gammaMinusHalf = -2.0 * (gammaHalf - ex / r);
    const double gammaMinusThreeHalves = (ex / (r * t) - gammaMinusHalf) * (2.0 / 3.0);
    // helPME convolveEV, rPower = 6, scale = -1, Gamma(3) = 2.
    const double p = -pow(pi, 4.5) / (2.0 * b.volume) * k2 * sqrt(k2) * moduli[x] * moduli[b.dim[0] + y] *
                     moduli[b.dim[0] + b.dim[1] + z];
    key.coefficient = p * gammaMinusThreeHalves;
    key.stress = p * gammaMinusHalf / k2;
  }
  result[index] = key;
}

__global__ void convolveEnergyVirial(Box b, const Influence* table, cufftDoubleComplex* grid, int count,
                                     double* partial)
{
  double a[nFields]{};
  const int half = b.dim[0] / 2 + 1;
  for (int i = blockIdx.x * lanes + threadIdx.x; i < count; i += gridDim.x * lanes)
  {
    const int x = i % half, y = i / half % b.dim[1], z = i / (half * b.dim[1]);
    const auto f = grid[i];
    const double norm2 = f.x * f.x + f.y * f.y;
    const bool plane = x == 0 || x == half - 1;  // even meshes only
    const double multiplicity = plane ? 1.0 : 2.0;
    const Influence c = table[i];
    const double energy = (i == 0) ? -pow(pi, 1.5) * pow(b.alpha, 3) * norm2 / (6.0 * b.volume)
                                   : 0.5 * multiplicity * c.coefficient * norm2;
    a[0] += energy;
    int field = 1;
    for (int j = 0; j < 3; ++j)
      for (int k = j; k < 3; ++k)
        a[field++] += (j == k ? energy : 0.0) - multiplicity * norm2 * c.stress * c.m[j] * c.m[k];
    double influence = c.coefficient;
    if (plane)
    {
      // cuFFT's C2R input must be Hermitian, including the x Nyquist plane of a sheared lattice.
      const int partner = (((b.dim[2] - z) % b.dim[2]) * b.dim[1] + (b.dim[1] - y) % b.dim[1]) * half + x;
      influence = 0.5 * (influence + table[partner].coefficient);
    }
    grid[i] = {f.x * influence, f.y * influence};
  }
  for (int j = 0; j < nFields; ++j)
  {
    const double v = reduce(a[j]);
    if (threadIdx.x == 0) partial[blockIdx.x * nFields + j] = v;
  }
}

__global__ void gather(Box b, const Spline* all, const double* phi, double* gradient)
{
  const int site = blockIdx.x;
  const Spline* s = all + 3 * site;
  double g[3]{};
  for (int i = threadIdx.x; i < order * order * order; i += lanes)
  {
    const int x = i % order, y = i / order % order, z = i / (order * order);
    const int index = (((s[2].first + z) % b.dim[2] * b.dim[1] + (s[1].first + y) % b.dim[1]) * b.dim[0] +
                       (s[0].first + x) % b.dim[0]);
    const double p = phi[index];
    g[0] += p * s[0].dw[x] * s[1].w[y] * s[2].w[z];
    g[1] += p * s[0].w[x] * s[1].dw[y] * s[2].w[z];
    g[2] += p * s[0].w[x] * s[1].w[y] * s[2].dw[z];
  }
  for (int j = 0; j < 3; ++j) g[j] = reduce(g[j]) * b.dim[j];
  if (threadIdx.x == 0)
    for (int k = 0; k < 3; ++k)
      gradient[3 * site + k] +=
          b.q[site % 3] * (g[0] * b.inv[3 * k] + g[1] * b.inv[3 * k + 1] + g[2] * b.inv[3 * k + 2]);
}

__global__ void realPairs(Box b, int sites, const double* xyz, double* gradient, double* partial)
{
  const int i = blockIdx.x;
  const double* p = xyz + 3 * i;
  double a[nFields]{}, g[3]{};
  for (int j = threadIdx.x; j < sites; j += lanes)
  {
    if (i == j) continue;
    double f[3], d[3], r2 = 0.0;
    for (int k = 0; k < 3; ++k)
    {
      f[k] = b.inv[k] * (p[0] - xyz[3 * j]) + b.inv[k + 3] * (p[1] - xyz[3 * j + 1]) +
             b.inv[k + 6] * (p[2] - xyz[3 * j + 2]);
      f[k] -= round(f[k]);
    }
    for (int k = 0; k < 3; ++k)
    {
      d[k] = b.h[k] * f[0] + b.h[k + 3] * f[1] + b.h[k + 6] * f[2];
      r2 += d[k] * d[k];
    }
    if (r2 > b.cutoff * b.cutoff) continue;
    if (!(r2 > 1.e-20))
    {
      a[0] = nan("");
      continue;
    }
    const double r = sqrt(r2), inv2 = 1.0 / r2, inv6 = inv2 * inv2 * inv2;
    const bool oi = i % 3 == 0, oj = j % 3 == 0;
    // Pinned MBX 1.4.0 disptools.cpp::GetC6 for standard MB-pol.
    const double c6 = oi && oj ? 237.3212214147944 : (oi || oj ? 83.49556669872743 : 20.09358600184719);
    const double damp = oi && oj ? 9.295485815062264 : (oi || oj ? 9.775202425217957 : 9.406475169954112);
    const double qpair = b.q[i % 3] * b.q[j % 3] * inv6, t = b.alpha * b.alpha * r2, ex = exp(-t);
    const double p2 = 1.0 + t + 0.5 * t * t, corr = qpair * (1.0 - p2 * ex);
    double energy = corr, radial = -6.0 * qpair * (1.0 - (p2 + t * t * t / 6.0) * ex) * inv2;
    if (i / 3 != j / 3)
    {
      double sw = 1.0, dsw = 0.0;
      if (r > b.cutoff - 1.0)
      {
        const double u = pi * (r - (b.cutoff - 1.0));
        sw = 0.5 * (1.0 + cos(u));
        dsw = -0.5 * pi * sin(u);
      }
      const double ttd = damp * r, x2 = ttd * ttd, x6 = x2 * x2 * x2;
      double term = 1.0, sum = 1.0;
      for (int n = 1; n <= 6; ++n)
      {
        term *= ttd / n;
        sum += term;
      }
      const double et = exp(-ttd), shortE = c6 * inv6 * (1.0 - et * sum);
      const double shortDeriv = 6.0 * shortE * inv2 - c6 * inv6 * damp * x6 * et / (720.0 * r);
      energy -= sw * shortE + (1.0 - sw) * qpair;
      radial += sw * shortDeriv + (1.0 - sw) * 6.0 * qpair * inv2 + dsw * (qpair - shortE) / r;
    }
    a[0] += 0.5 * energy;  // directed atom pairs, one block owns the gradient of its central atom
    int field = 1;
    for (int k = 0; k < 3; ++k)
    {
      g[k] += radial * d[k];
      for (int l = k; l < 3; ++l) a[field++] -= 0.5 * radial * d[k] * d[l];
    }
  }
  for (int k = 0; k < 3; ++k)
  {
    const double v = reduce(g[k]);
    if (threadIdx.x == 0) gradient[3 * i + k] = v;
  }
  for (int k = 0; k < nFields; ++k)
  {
    const double v = reduce(a[k]);
    if (threadIdx.x == 0) partial[i * nFields + k] = v;
  }
}

__global__ void totals(const double* pairs, int sites, const double* reciprocal, int blocks, Box b, double* result)
{
  const int field = blockIdx.x;
  double v = 0.0;
  for (int i = threadIdx.x; i < sites; i += lanes) v += pairs[i * nFields + field];
  for (int i = threadIdx.x; i < blocks; i += lanes) v += reciprocal[i * nFields + field];
  v = reduce(v);
  if (threadIdx.x == 0)
  {
    if (field == 0) v += pow(b.alpha, 6) / 12.0 * (sites / 3) * (b.q[0] * b.q[0] + b.q[1] * b.q[1] + b.q[2] * b.q[2]);
    result[field] = v;
  }
}

// h and inv use the column-major MBX layout. Return false for a singular, left-handed or undersized cell.
inline bool setCell(Box& b, const double* h)
{
  std::copy_n(h, 9, b.h);
  const double* a = h;
  const double* v = h + 3;
  const double* c = h + 6;
  for (int k = 0; k < 3; ++k)
  {
    const int i = (k + 1) % 3, j = (k + 2) % 3;
    b.inv[3 * k] = v[i] * c[j] - v[j] * c[i];
    b.inv[3 * k + 1] = c[i] * a[j] - c[j] * a[i];
    b.inv[3 * k + 2] = a[i] * v[j] - a[j] * v[i];
  }
  b.volume = a[0] * b.inv[0] + a[1] * b.inv[3] + a[2] * b.inv[6];
  if (!(b.volume > 0.0) || !std::isfinite(b.volume)) return false;
  for (double& vInv : b.inv) vInv /= b.volume;
  for (int k = 0; k < 3; ++k)
    if (2.0 * b.cutoff * std::hypot(b.inv[k], std::hypot(b.inv[k + 3], b.inv[k + 6])) > 1.0 + 1.e-12) return false;
  return true;
}

inline int evaluate(int waters, const double* xyz, const double* box, const int* mesh, int splineOrder, double alpha,
                    double cutoff, const double* q, double* energy, double* grad, double* virial)
{
  if (waters < 1 || waters > std::numeric_limits<int>::max() / 24 || !xyz || !box || !mesh || !q || !energy || !grad ||
      !virial || splineOrder != order || !std::isfinite(alpha) || !(alpha > 0.0) || !std::isfinite(cutoff) ||
      !(cutoff > 1.0))
    return 1;
  Box b{};
  b.alpha = alpha;
  b.cutoff = cutoff;
  if (!setCell(b, box)) return 1;
  size_t count = 1;
  for (int d = 0; d < 3; ++d)
  {
    if (mesh[d] < order || mesh[d] > 32767 || mesh[d] % 2 || !std::isfinite(q[d]) ||
        count > size_t(std::numeric_limits<int>::max() - lanes) / size_t(mesh[d]))
      return 1;
    b.q[d] = q[d];
    b.dim[d] = mesh[d];
    count *= mesh[d];
  }
  const int freqs = int(count / mesh[0] * (mesh[0] / 2 + 1));
  const int sites = 3 * waters;
  for (size_t i = 0; i < 3 * size_t(sites); ++i)
    if (!std::isfinite(xyz[i])) return 1;
  const auto fail = [](int code)
  {
    cudaGetLastError();
    return code;
  };
  int dev;
  if (cudaGetDevice(&dev) != cudaSuccess) return fail(2);
  // One per CUDA device used by this host thread. cuFFT plans live across coordinate and cell changes.
  static thread_local std::map<int, WorkspacePtr> contexts;
  auto& pointer = contexts[dev];
  if (!pointer || !std::equal(mesh, mesh + 3, pointer->dim))
  {
    WorkspacePtr next(new Workspace);
    next->device = dev;
    auto mods = inverseSplineModuli(mesh);
    if (!next->moduli.need(mods.size()) || !next->realGrid.need(count) || !next->fftGrid.need(freqs) ||
        !next->influence.need(freqs) || !next->sum.need(nFields))
      return fail(2);
    if (cufftPlan3d(&next->forward, mesh[2], mesh[1], mesh[0], CUFFT_D2Z) != CUFFT_SUCCESS) return fail(2);
    next->hasForward = true;
    if (cufftPlan3d(&next->inverse, mesh[2], mesh[1], mesh[0], CUFFT_Z2D) != CUFFT_SUCCESS) return fail(2);
    next->hasInverse = true;
    if (cudaMemcpy(next->moduli.p, mods.data(), mods.size() * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess)
      return fail(2);
    std::copy_n(mesh, 3, next->dim);
    pointer = std::move(next);
  }
  Workspace& ctx = *pointer;
  const int blocks = std::min(256, (freqs + lanes - 1) / lanes);
  if (!ctx.xyz.need(size_t(3) * sites) || !ctx.gradient.need(size_t(3) * sites) || !ctx.axes.need(size_t(3) * sites) ||
      !ctx.realPartial.need(size_t(nFields) * sites) || !ctx.reciprocalPartial.need(size_t(nFields) * blocks))
    return fail(2);
  if (!ctx.coefficientsReady || ctx.current.alpha != alpha || !std::equal(b.h, b.h + 9, ctx.current.h))
  {
    prepareInfluence<<<(freqs + lanes - 1) / lanes, lanes>>>(b, ctx.moduli.p, freqs, ctx.influence.p);
    if (cudaGetLastError() != cudaSuccess) return 2;
    ctx.current = b;
    ctx.coefficientsReady = true;
  }
  if (cudaMemcpy(ctx.xyz.p, xyz, size_t(3) * sites * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess ||
      cudaMemset(ctx.realGrid.p, 0, count * sizeof(double)) != cudaSuccess)
    return fail(2);
  realPairs<<<sites, lanes>>>(b, sites, ctx.xyz.p, ctx.gradient.p, ctx.realPartial.p);
  assign<<<sites, lanes>>>(ctx.xyz.p, sites, b, ctx.axes.p, ctx.realGrid.p);
  if (cudaGetLastError() != cudaSuccess || cufftExecD2Z(ctx.forward, ctx.realGrid.p, ctx.fftGrid.p) != CUFFT_SUCCESS)
    return fail(2);
  convolveEnergyVirial<<<blocks, lanes>>>(b, ctx.influence.p, ctx.fftGrid.p, freqs, ctx.reciprocalPartial.p);
  if (cudaGetLastError() != cudaSuccess || cufftExecZ2D(ctx.inverse, ctx.fftGrid.p, ctx.realGrid.p) != CUFFT_SUCCESS)
    return fail(2);
  gather<<<sites, lanes>>>(b, ctx.axes.p, ctx.realGrid.p, ctx.gradient.p);
  totals<<<nFields, lanes>>>(ctx.realPartial.p, sites, ctx.reciprocalPartial.p, blocks, b, ctx.sum.p);
  double result[nFields];
  if (cudaGetLastError() != cudaSuccess ||
      cudaMemcpy(result, ctx.sum.p, sizeof(result), cudaMemcpyDeviceToHost) != cudaSuccess ||
      cudaMemcpy(grad, ctx.gradient.p, size_t(3) * sites * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
    return fail(2);
  if (!std::all_of(result, result + nFields, [](double x) { return std::isfinite(x); }) ||
      !std::all_of(grad, grad + size_t(3) * sites, [](double x) { return std::isfinite(x); }))
    return 3;
  *energy = result[0];
  int k = 1;
  for (int i = 0; i < 3; ++i)
    for (int j = i; j < 3; ++j) virial[3 * i + j] = virial[3 * j + i] = result[k++];
  return 0;
}
}  // namespace water_dispersion_gradient

extern "C" int raspa_gpu_water_dispersion_gradient(int waters, const double* xyz, const double* box, const int* mesh,
                                                   int splineOrder, double alpha, double cutoff, const double* q,
                                                   double* energy, double* gradient, double* virial)
{
  try
  {
    return water_dispersion_gradient::evaluate(waters, xyz, box, mesh, splineOrder, alpha, cutoff, q, energy, gradient,
                                               virial);
  }
  catch (...)
  {
    return 2;
  }  // No exception may cross the CUDA companion C ABI.
}
