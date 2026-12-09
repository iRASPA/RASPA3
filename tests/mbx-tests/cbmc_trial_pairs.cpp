#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "../../src/raspakit/cbmc/energy/trial_pairs.h"

import spatial_decomposition_settings;
import spatial_decomposition_device_step;
import spatial_decomposition_device_context;

using namespace raspa_cbmc_device;

static void close(double x, double ref)
{
  if (!std::isfinite(x) || std::abs(x - ref) > 1.e-11 * (1 + std::abs(ref)))
  {
    std::fprintf(stderr, "actual %.16g, expected %.16g\n", x, ref);
    throw std::runtime_error("CBMC trial component mismatch");
  }
}

int main()
{
  const char* backend = std::getenv("RASPA_MBX_GPU_DEVICE");
  const bool cuda = (!backend || std::string_view(backend) == "cuda") && deviceAvailable(PairDevice::CUDA);
  const bool opencl = (!backend || std::string_view(backend) == "opencl") && deviceAvailable(PairDevice::OpenCL) &&
                      createDeviceContext(PairDevice::OpenCL)->supportsDouble();
  if (!cuda && !opencl) return 77;
  Settings s{{20., 4., 0., 0., 20., 0., 0., 0., 20.},
             {.05, -.01, 0., 0., .05, 0., 0., 0., .05},
             36.,
             36.,
             36.,
             1.e4,
             .35,
             17.,
             1.,
             0.,
             1.,
             3,
             0,
             99,
             1};
  // Framework image at (-1,0,0), also reached by a translation along skew vector (4,20,0).
  std::array<Site, 1> host{{{23., 20., 0., -.8, 1, 1}}};
  std::array<Site, 2> guest{{{4., 0., 0., .5, 2, 1}, {5., 0., 0., .5, 2, 99}}};
  std::array<Site, 3> trials{{{1., 0., 0., .6, 0, 8}, {1., 0., 0., .6, 0, 1}, {4., 0., 0., .6, 0, 8}}};
  std::array<Potential, 9> p{};
  const Potential morse{8., 1.25, 2.5, .5, 2, 0}, lj{4., 64., 0., .125, 1, 0};
  p[3] = morse;
  p[6] = lj;
  std::array<Result, 3> r{};
  std::vector<double> coef;
  auto call = [&]
  {
    if (!raspa_device_cbmc_pairs(&s, host.data(), host.size(), guest.data(), guest.size(), trials.data(), trials.size(),
                                 1, p.data(), coef.data(), static_cast<int>(coef.size()), r.data()))
      throw std::runtime_error("FP64 CBMC kernel unavailable");
  };
  call();
  const double e = 1. - std::exp(-morse.b * (2. - morse.c)), a = 64. / 729.;
  close(r[0].frameworkVdw, morse.a * (e * e - 1.) - morse.shift);
  close(r[0].guestVdw, lj.a * a * (a - 1.) - lj.shift);
  close(r[0].frameworkCharge, -.8 * .6 * 17. * std::erfc(.7) / 2.);
  close(r[0].guestCharge, .5 * .6 * 17. * std::erfc(1.05) / 3.);
  if (r[0].hostClash || r[0].guestClash || r[1].guestClash || r[2].hostClash || !r[2].guestClash)
    throw std::runtime_error("wrong overlap source");
  close(r[1].guestVdw, 0.);
  close(r[1].guestCharge, 0.);

  // Change the interpolation table without changing its address/shape.
  s.rrMax = 36.;
  coef.resize(36 * 4, 0.);
  for (std::size_t i = 0; i < 36; ++i) coef[4 * i + 3] = 1.5;
  call();
  close(r[0].frameworkCharge, -.8 * .6 * 17. * 1.5);
  for (std::size_t i = 0; i < 36; ++i) coef[4 * i + 3] = 2.;
  call();
  close(r[0].frameworkCharge, -.8 * .6 * 17. * 2.);

  // Change a host site and swap the host pair type at fixed size.
  host[0] = trials[0];
  host[0].type = 1;
  p[3] = lj;
  call();
  if (!r[0].hostClash || r[0].guestClash) throw std::runtime_error("updated host overlap");
  std::puts("PASS skew and periodic CO2 candidate energies, old-id and skipped guest, clashes and cache refresh");
}
