// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme/tests. Retry test for the host build of the companion.
// check-cpu-standin.sh builds and runs it. It needs the stand-in CUDA runtime (cpu-standin/cuda_runtime.h),
// which can make one operation fail: a device allocation, a host-to-device copy (the destination then holds
// NaN), a kernel (asynchronous fault) or a cuFFT plan. The test makes each such operation of one call fail
// in turn. The failed call must throw an exception whose message starts with "MBX CUDA PME". After a failed
// allocation, upload or plan, all later calls must give the CPU result: no cache may keep data of the failed
// call, and no error record may stay. A kernel fault is sticky on a device, so the test does not check the
// calls after a kernel fault.
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "potential/electrostatics/helpme.h"

// Defined by the stand-in runtime in the host build of the companion.
extern "C" int mbx_standin_fail(const char *operation, long n);

namespace
{

using Matrix = helpme::Matrix<double>;
using Pme = helpme::PMEInstance<double>;
using Values = std::vector<double>;

// One instance: mesh, cell (Angstrom, degree), kappa (1/Angstrom) and its sites.
struct Case
{
  int a, b, c, order;
  std::array<double, 6> cell;
  double kappa;
  Values xyz;      // [site][x, y, z] (Angstrom)
  Values charges;  // [site]
};

void configure(Pme &pme, const Case &k)
{
  pme.setup(1, k.kappa, k.order, k.a, k.b, k.c, 1.0, 1);
  pme.setLatticeVectors(k.cell[0], k.cell[1], k.cell[2], k.cell[3], k.cell[4], k.cell[5], Pme::LatticeType::XAligned);
}

Case make(int a, int b, int c, int order, std::array<double, 6> cell, double kappa, int sites, int seed)
{
  Case k{a, b, c, order, cell, kappa, {}, {}};
  for (int i = 0; i < sites; ++i)
  {
    for (int axis = 0; axis < 3; ++axis)
      k.xyz.push_back(cell[axis] * std::fmod(0.137 * (i + 1) * (axis + 2) + 0.071 * seed, 1.0));
    k.charges.push_back((i % 2 ? -0.4 : 0.4) + 0.01 * seed);
  }
  return k;
}

// Potential and field at the sites (computePRec level 1).
Values compute(Pme &pme, Case &k, bool device)
{
  const std::size_t n = k.charges.size();
  Matrix charges(k.charges.data(), n, 1), xyz(k.xyz.data(), n, 3), result(n, 4);
  mbx_gpu_pme_set_enabled(device);
  try
  {
    pme.computePRec(0, charges, xyz, xyz, 1, result);
  }
  catch (...)
  {
    mbx_gpu_pme_set_enabled(0);
    throw;
  }
  mbx_gpu_pme_set_enabled(0);
  return Values(result[0], result[0] + 4 * n);
}

void compare(const Values &cpu, const Values &device, const std::string &label)
{
  for (std::size_t i = 0; i < cpu.size(); ++i)
  {
    const double error = std::abs(cpu[i] - device[i]);
    if (!(error <= 5e-11 * (1 + std::abs(cpu[i]))))
      throw std::runtime_error("CPU/CUDA mismatch in " + label + ", value " + std::to_string(i));
  }
}

// Runs in a new thread, so that the caches of the bridge and the workspace of the companion are new.
// Returns false if the failure was not used, that is n is past the last such operation of the call.
bool scenario(std::vector<Case> &cases, const std::vector<Values> &references, const char *operation, long n)
{
  const std::string label = std::string(operation) + " " + std::to_string(n);
  std::vector<Pme> pme(cases.size());
  mbx_gpu_pme_set_enabled(1);  // MBX turns the device on before the setup
  for (std::size_t i = 0; i < cases.size(); ++i) configure(pme[i], cases[i]);
  mbx_gpu_pme_set_enabled(0);
  compare(references[0], compute(pme[0], cases[0], true), label + ", first instance");
  compare(references[1], compute(pme[1], cases[1], true), label + ", second instance");
  // The third instance has a new mesh, kappa and more sites: every cache misses and every buffer grows.
  mbx_standin_fail(operation, n);
  bool failed = false;
  try
  {
    compare(references[2], compute(pme[2], cases[2], true), label + ", call without a failure");
  }
  catch (const std::exception &error)
  {
    const std::string text = error.what();
    if (text.rfind("MBX CUDA PME", 0) != 0) throw;
    // An asynchronous fault must belong to this call, not to a later one.
    const bool kernel = std::string(operation) == "kernel";
    if (kernel && text.find("run spread, FFT, convolution and gather") == std::string::npos)
      throw std::runtime_error(label + ": kernel fault reported as: " + text);
    failed = true;
  }
  mbx_standin_fail(operation, -1);
  // On a device, a kernel fault is sticky: all later CUDA calls of the process fail. The stand-in clears the
  // fault. Thus a check of the later calls after a kernel fault would test a recovery that a device cannot do.
  if (std::string(operation) == "kernel") return failed;
  // The second instance first: its row lists and spline table were the last ones that the companion kept.
  // Then the first instance: the third key replaced its influence function. Then the failed call again.
  compare(references[1], compute(pme[1], cases[1], true), label + ", second instance after the failure");
  compare(references[0], compute(pme[0], cases[0], true), label + ", first instance after the failure");
  compare(references[2], compute(pme[2], cases[2], true), label + ", retry of the failed call");
  return failed;
}

}  // namespace

int main()
{
  try
  {
    std::vector<Case> cases{make(16, 18, 20, 5, {12.0, 13.0, 15.0, 90.0, 90.0, 90.0}, 0.40, 12, 1),
                            make(18, 16, 20, 5, {13.0, 12.0, 15.0, 90.0, 90.0, 100.0}, 0.45, 12, 2),
                            make(24, 25, 27, 6, {14.0, 15.0, 16.0, 80.0, 95.0, 105.0}, 0.50, 20, 3)};
    std::vector<Values> references;
    for (Case &k : cases)
    {
      Pme pme;
      configure(pme, k);
      references.push_back(compute(pme, k, false));
    }
    int failures = 0;
    for (const char *operation : {"malloc", "upload", "kernel", "plan"})
    {
      for (long n = 0;; ++n)
      {
        bool failed = false;
        std::exception_ptr error;
        std::thread worker(
            [&]
            {
              try
              {
                failed = scenario(cases, references, operation, n);
              }
              catch (...)
              {
                error = std::current_exception();
              }
            });
        worker.join();
        if (error) std::rethrow_exception(error);
        if (!failed) break;
        ++failures;
      }
    }
    std::cout << "check-standin-faults: " << failures
              << " injected failures; after each failed allocation, upload or plan, every later call matched"
                 " the CPU\n";
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << "check-standin-faults: FAILED: " << error.what() << '\n';
    return 1;
  }
}
