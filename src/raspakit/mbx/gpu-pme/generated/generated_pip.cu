#include "../generated_pip.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>
#ifndef RASPA_PIP_CPU_TEST
#include <cuda_runtime.h>
#define PIP_DEVICE __device__ __forceinline__
#else
#define PIP_DEVICE inline
#endif

namespace
{
std::atomic<unsigned long long> gradientCalls{};
enum Operation : int { Add, Sub, Mul, Inv, Sqrt, Exp, Switch, Blend, Mac };
struct Instruction
{
  Operation code;
  int a, b;
};

struct Radial
{
  int a, b;
  double r0, k;
};

struct Model
{
  const char* species[3];
  size_t sizes[3];
  const Instruction* code;
  const double* constants;
  int nops, nconstants, switchSlot;
  const Radial* hostRadials;
  int nradials;
};
#include "generated_models.inc"

// One thread interprets the generated arithmetic graph for one cluster. Store
// each intermediate across consecutive threads to coalesce both sweeps. The
// reverse pass differentiates the exact same PIP, virtual sites and switch.
constexpr int stride = 256;
constexpr double pi = 3.141592653589793238462643383279502884;
PIP_DEVICE double operand(int id, const double* values, const double* constants)
{
  return id < 0 ? constants[-1 - id] : values[id * stride];
}

template <bool gradients>
PIP_DEVICE void evaluate(const Instruction* code, const double* constants, const int nops, const int switchSlot,
                         const int nxyz, const double* coordinates, double* scratch, double* result)
{
  for (int i = 0; i < nxyz; ++i) scratch[i * stride] = coordinates[i];
  const int end = nxyz + nops;
  for (int i = nxyz; i < end; ++i)
  {
    const Instruction op = code[i - nxyz];
    const double x = operand(op.a, scratch, constants);
    // The second operand is read by the instructions that have one. It was read for every instruction, also for
    // the unary ones and for an Exp that takes its value from the host, whose field holds no operand but the
    // index of a radial variable. With the programs of the generator (prepare.py) that read stayed inside its
    // array and its value was not used (a unary instruction carries 0, the first coordinate, and the Exp of the
    // host -1 - j with j below the fifteen radial variables, one of the first constants of a program that has two
    // for each of them), but nothing here held it there for another program.
    double value = 0.0;
    switch (op.code)
    {
      case Add: value = x + operand(op.b, scratch, constants); break;
      case Mac:
      {
        const Instruction mul = code[op.a - nxyz];
        value = fma(operand(mul.a, scratch, constants), operand(mul.b, scratch, constants),
                    operand(op.b, scratch, constants));
        break;
      }
      case Sub: value = x - operand(op.b, scratch, constants); break;
      case Mul: value = x * operand(op.b, scratch, constants); break;
      case Inv: value = 1.0 / x; break;
      case Sqrt: value = sqrt(x); break;
      case Exp:
        value = op.b < 0 ? coordinates[nxyz - 1 - op.b] : exp(x);
        break;
      case Blend:
      {
        const double w = cos((x - 1.0) * pi / 2.0);
        value = x < 1.0 ? 0.0 : x > 2.0 ? 1.0 : 1.0 - w * w;
        break;
      }
      case Switch:
      {
        // (the inner distance, a constant, with the outer one next to it)
        const double y = operand(op.b, scratch, constants);
        const double outer = constants[-op.b];
        value = x > outer ? 0.0 : x <= y ? 1.0 : 0.5 * (1.0 + cos((x - y) * (pi / (outer - y))));
        break;
      }
    }
    if (i == switchSlot && value == 0.0)
    {
      for (int k = 0; k <= (gradients ? nxyz : 0); ++k) result[k] = 0.0;
      return;
    }
    scratch[i * stride] = value;
  }
  result[0] = scratch[(end - 1) * stride];
  if constexpr (gradients)
  {
    double* g = scratch + end * stride;
    for (int i = 0; i < end; ++i) g[i * stride] = 0.0;
    g[(end - 1) * stride] = 1.0;
    for (int i = end - 1; i >= nxyz; --i)
    {
      const Instruction op = code[i - nxyz];
      const double x = operand(op.a, scratch, constants);
      const double value = scratch[i * stride];
      const double u = g[i * stride];
      double dx = 0.0;
      double dy = 0.0;
      switch (op.code)
      {
        case Mac:
        case Add: dx = u; dy = u; break;
        case Sub: dx = u; dy = -u; break;
        case Mul: dx = u * operand(op.b, scratch, constants); dy = u * x; break;
        case Inv: dx = -u * value * value; break;
        case Sqrt: dx = (0.5 * u) / value; break;
        case Exp: dx = u * value; break;
        case Blend:
          if (x > 1.0 && x < 2.0) dx = u * pi * 0.5 * sin((x - 1.0) * pi);
          break;
        case Switch:
        {
          const double y = operand(op.b, scratch, constants);
          const double outer = constants[-op.b];
          const double scale = pi / (outer - y);
          if (x > y && x <= outer) dx = -0.5 * u * scale * sin((x - y) * scale);
          break;
        }
      }
      if (op.a >= 0) g[op.a * stride] += dx;
      if (op.b >= 0) g[op.b * stride] += dy;
    }
    for (int i = 0; i < nxyz; ++i) result[i + 1] = g[i * stride];
  }
}

#ifndef RASPA_PIP_CPU_TEST
template <bool gradients>
__global__ void run(const Instruction* code, const double* constants, int nops, int switchSlot, int nxyz, int step, int n,
                    const double* coordinates, double* scratch, double* results)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
  {
    evaluate<gradients>(code, constants, nops, switchSlot, nxyz, coordinates + i * step,
                        scratch + i, results + i * (gradients ? nxyz + 1 : 1));
  }
}

template <typename T>
struct Buffer
{
  T* ptr{};
  size_t capacity{};
  ~Buffer() { release(); }
  void release()
  {
    if (ptr) cudaFree(ptr);
    ptr = nullptr;
    capacity = 0;
  }

  bool reserve(size_t n)
  {
    if (capacity >= n) return true;
    T* next = nullptr;
    if (cudaMalloc(&next, sizeof(T) * n) != cudaSuccess) return false;
    if (ptr) cudaFree(ptr);
    ptr = next;
    capacity = n;
    return true;
  }

  bool upload(const T* src, size_t n)
  {
    return reserve(n) && cudaMemcpy(ptr, src, sizeof(T) * n, cudaMemcpyHostToDevice) == cudaSuccess;
  }
};

struct Workspace
{
  const Model* loaded{};
  int device{-1};
  Buffer<Instruction> code;
  Buffer<double> constants, xyz, scratch, results;

  // The buffers are those of the device the workspace is bound to, which need not be the current one when the
  // thread ends: freed on another device the calls fail and the memory stays. The owning device is made current.
  ~Workspace()
  {
    int now = -1;
    const bool switched =
        device >= 0 && cudaGetDevice(&now) == cudaSuccess && now != device && cudaSetDevice(device) == cudaSuccess;
    code.release();
    constants.release();
    xyz.release();
    scratch.release();
    results.release();
    if (switched) cudaSetDevice(now);
    cudaGetLastError();
  }

  bool load(const Model& m)
  {
    if (loaded == &m) return true;
    loaded = nullptr;
    if (!code.upload(m.code, m.nops) || !constants.upload(m.constants, m.nconstants)) return false;
    loaded = &m;
    return true;
  }
};
#endif

bool calculate(const Model& m, const double* x, size_t count, int nxyz, bool gradients, double* out)
{
  const int width = gradients ? nxyz + 1 : 1;
  const int step = nxyz + m.nradials;
  const size_t slots = size_t(m.nops + nxyz) * stride * (gradients ? 2 : 1);
#ifdef RASPA_PIP_CPU_TEST
  std::vector<double> scratch(slots);
  for (size_t i = 0; i < count; ++i)
  {
    auto test = gradients ? evaluate<true> : evaluate<false>;
    test(m.code, m.constants, m.nops, m.switchSlot, nxyz, x + i * step, scratch.data(), out + i * width);
  }
#else
  // Per-device ownership prevents accidental reuse after a change of CUDA device.
  // A failed call returns false for the native fallback. Read the runtime's error record
  // here, so that it is not reported again by an unrelated launch check of this thread.
  const auto fail = [] { cudaGetLastError(); return false; };
  int device;
  if (cudaGetDevice(&device) != cudaSuccess) return fail();
  thread_local int boundDevice = device;
  if (device != boundDevice) return false;
  thread_local Workspace w;
  w.device = boundDevice;
  if (!w.load(m) || !w.scratch.reserve(slots) || !w.xyz.upload(x, count * step) || !w.results.reserve(count * width))
    return fail();
  for (size_t start = 0; start < count; start += stride)
  {
    const int n = int(std::min(count - start, size_t(stride)));
    int grid = (n + 31) / 32;
    if (gradients)
      run<true><<<grid, 32>>>(w.code.ptr, w.constants.ptr, m.nops, m.switchSlot, nxyz, step, n, w.xyz.ptr + start * step,
                              w.scratch.ptr, w.results.ptr + start * width);
    else
      run<false><<<grid, 32>>>(w.code.ptr, w.constants.ptr, m.nops, m.switchSlot, nxyz, step, n, w.xyz.ptr + start * step,
                               w.scratch.ptr, w.results.ptr + start * width);
    if (cudaGetLastError() != cudaSuccess) return false;
  }
  if (cudaMemcpy(out, w.results.ptr, count * width * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess)
    return fail();
#endif
  return std::all_of(out, out + count * width, [](double x) { return std::isfinite(x); });
}

const Model* findModel(const char* const* names, const size_t* atoms, std::array<int, 3>& order)
{
  for (const auto& model : models)
  {
    order = {0, 1, 2};
    do
    {
      int i = 0;
      for (; i < 3; ++i)
        if (model.sizes[i] != atoms[order[i]] || std::strcmp(model.species[i], names[order[i]]) != 0) break;
      if (i == 3)
      {
        // MBX's e3b sorting may exchange the two equivalent waters. Preserve
        // that order as well as the fitted species layout for round-off parity.
        if (atoms[2])
        {
          std::array<int, 3> native{0, 1, 2};
          auto less = [&](int a, int b) { return std::strcmp(names[native[a]], names[native[b]]) < 0; };
          if (less(2,0) && less(2,1)) std::swap(native[0],native[2]);
          if (less(1,0) && less(2,0)) std::swap(native[0],native[2]);
          else if (less(0,1) && less(2,1)) std::swap(native[1],native[2]);
          if (less(1,0)) std::swap(native[0],native[1]);
          std::array<bool, 3> used{};
          for (int j = 0; j < 3; ++j)
            for (int k : native)
              if (!used[k] && std::strcmp(model.species[j], names[k]) == 0)
              {
                order[j] = k;
                used[k] = true;
                break;
              }
        }
        return &model;
      }
    } while (std::next_permutation(order.begin(), order.end()));
  }
  return nullptr;
}
} // namespace

extern "C" int raspa_generated_pip_batch(
    const char* a, const char* b, const char* c, size_t na, size_t nb, size_t nc, size_t count,
    const double* xa, const double* xb, const double* xc, double* energies, double* ga, double* gb, double* gc,
    double* virials) noexcept
try
{
  if (!a || !b || !na || !nb || (nc && !c)) return 2;
  const char* names[]{a, b, c ? c : ""};
  const size_t atoms[]{na, nb, nc};
  std::array<int, 3> order;
  const Model* model = findModel(names, atoms, order);
  if (!model) return 1;
  if (count == 0) return 0;
  if (!xa || !xb || (nc && !xc) || !energies) return 2;
  const double* xyz[]{xa, xb, xc};
  double* g[]{ga, gb, gc};
  if ((ga || gb || gc) && (!ga || !gb || (nc && !gc))) return 2;
  const bool derivatives = ga || virials;
  const int nxyz = int(3 * (na + nb + nc));
  const int width = derivatives ? nxyz + 1 : 1;
  const int step = nxyz + model->nradials;
  if (count > std::numeric_limits<size_t>::max() / (step + 1) / sizeof(double)) return 2;
  std::vector<double> input(count * step), result(count * width);
  for (size_t i = 0; i < count; ++i)
  {
    double* row = input.data() + i * step;
    double* dst = row;
    for (int j : order)
    {
      if (atoms[j]) dst = std::copy_n(xyz[j] + i * 3 * atoms[j], 3 * atoms[j], dst);
    }
    // Append only the sensitive radial basis. Use the same FP64 operation
    // order and host libm call as MBX, then transfer a single packed input.
    for (int j = 0; j < model->nradials; ++j)
    {
      const auto& r = model->hostRadials[j];
      const double dx = row[r.a] - row[r.b];
      const double dy = row[r.a+1] - row[r.b+1];
      const double dz = row[r.a+2] - row[r.b+2];
      const double rr = std::fma(dz, dz, std::fma(dx, dx, dy*dy));
      row[nxyz+j] = std::exp(r.k * (r.r0 - std::sqrt(rr)));
    }
  }
  if (!calculate(*model, input.data(), count, nxyz, derivatives, result.data())) return 3;
  for (size_t i = 0; i < count; ++i)
  {
    const double* row = result.data() + i * width;
    energies[i] = row[0];
    if (ga)
    {
      size_t start = 1;
      for (int j : order)
      {
        if (atoms[j]) std::copy_n(row + start, 3 * atoms[j], g[j] + i * 3 * atoms[j]);
        start += 3 * atoms[j];
      }
    }
    if (virials)
    {
      double* v = virials + 9 * i;
      for (int j = 0; j < 3; ++j)
        for (int k = j; k < 3; ++k)
        {
          double s = 0.0;
          for (int atom = 0; atom < nxyz; atom += 3)
            s -= input[i * step + atom + j] * row[1 + atom + k];
          v[3*j+k] = v[3*k+j] = s;
        }
    }
  }
  if (derivatives) gradientCalls.fetch_add(1, std::memory_order_relaxed);
  return 0;
}
catch (...)
{
  return 4;
}

extern "C" unsigned long long raspa_generated_pip_gradient_calls() noexcept
{
  return gradientCalls.load(std::memory_order_relaxed);
}
