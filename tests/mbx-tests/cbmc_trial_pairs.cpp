#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "../../src/raspakit/cbmc/energy/trial_pairs.h"

import potential_ewald_real_space_table;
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
  EwaldRealSpaceTable publicTable{.coefficients = {}};
  auto& coef = publicTable.coefficients;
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
  if (!raspa_device_cbmc_pairs_buffered(&s, host.data(), host.size(), guest.data(), guest.size(), trials.data(),
                                        trials.size(), 1, p.data(), coef.data(), static_cast<int>(coef.size()),
                                        r.data(), false, nullptr, nullptr, true))
    throw std::runtime_error("buffered scoring of the modified public Ewald table failed");
  close(r[0].frameworkCharge, -.8 * .6 * 17. * 2.);

  // Change a host site and swap the host pair type at fixed size.
  host[0] = trials[0];
  host[0].type = 1;
  p[3] = lj;
  call();
  if (!r[0].hostClash || r[0].guestClash) throw std::runtime_error("updated host overlap");
  // Mutate the authoritative state between moves. Alternate rejected trial backgrounds and
  // stable states, reindex a swap-deletion, and reconstruct the state at another address.
  std::vector<Site> current(321);
  for (std::size_t i = 0; i < current.size(); ++i)
    current[i] = {
        4.1 + 0.08 * (i % 11), 2.0 + 0.1 * (i % 5), 0.5, (i % 2 ? 0.5 : -0.25), 2, static_cast<unsigned>(11 + i / 3)};
  std::array<Site, 3> candidates = trials;
  std::array<Result, 3> reference{}, resident{};
  int systemA = 0, systemB = 0;
  auto checkBackground = [&](const std::vector<Site>& background, const void* owner)
  {
    for (bool useResident : {false, true})
    {
      auto& out = useResident ? resident : reference;
      if (!raspa_device_cbmc_pairs(&s, host.data(), static_cast<int>(host.size()), background.data(),
                                   static_cast<int>(background.size()), candidates.data(),
                                   static_cast<int>(candidates.size()), 1, p.data(), coef.data(),
                                   static_cast<int>(coef.size()), out.data(), useResident, owner))
        throw std::runtime_error("resident test did not run the FP64 kernel");
    }
    for (std::size_t i = 0; i < resident.size(); ++i)
    {
      close(resident[i].frameworkVdw, reference[i].frameworkVdw);
      close(resident[i].frameworkCharge, reference[i].frameworkCharge);
      close(resident[i].guestVdw, reference[i].guestVdw);
      close(resident[i].guestCharge, reference[i].guestCharge);
      if (resident[i].hostClash != reference[i].hostClash || resident[i].guestClash != reference[i].guestClash)
        throw std::runtime_error("resident overlap mismatch");
    }
  };
  checkBackground(current, &systemA);
  candidates[0].x += 0.1;  // a new trial leaves the accepted background unchanged
  checkBackground(current, &systemA);
  auto provisional = current;
  provisional[17].x += 1.1;
  checkBackground(provisional, nullptr);  // scratch only
  checkBackground(current, &systemA);     // rollback
  current[83].y += 0.8;                   // one accepted displacement
  checkBackground(current, &systemA);
  current.push_back({4.6, 3.0, 0.1, -0.5, 2, 300});
  checkBackground(current, &systemA);
  current[27] = current.back();
  current[27].molecule = 19;
  current.pop_back();
  checkBackground(current, &systemA);
  checkBackground(provisional, &systemB);
  checkBackground(current, &systemA);
  current.clear();
  checkBackground(current, &systemA);
  std::puts("PASS skew and periodic CO2 candidate energies, old-id and skipped guest, clashes and cache refresh");
}
