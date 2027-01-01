// Compare actual MBX scalar sums including trimer wedges and trial rollback, plus optional bulk fixture.
#include "../../src/raspakit/mbx/local_water_clusters.hpp"

#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace
{
using XYZ = std::vector<double>;

void appendWater(XYZ& xyz, double x, double y, double z)
{
  xyz.insert(xyz.end(), {x, y, z, x + 0.9572, y, z, x - 0.239987, y + 0.926627, z});
}

void shift(XYZ& xyz, std::size_t monomer, std::size_t axis, double d)
{
  for (std::size_t atom = 0; atom < 3; ++atom) xyz[9 * monomer + 3 * atom + axis] += d;
}

void check(bool value, const char* message)
{
  if (!value) throw std::runtime_error(message);
}

// The margins for rounding in the filters of the caches depend on the cell only. They count on
// systools::FixMonomerCoordinates to put the first atoms into the central cell: molecules that have drifted
// through many cells are then kept whenever the search of MBX takes them, also at the cutoff itself.
void checkDriftedMolecules()
{
  const double eps = std::numeric_limits<double>::epsilon();
  std::size_t taken = 0;
  for (const XYZ& box : {XYZ{20.3, 0, 0, 0, 20.3, 0, 0, 0, 20.3}, XYZ{26., 0, 0, -13., 22.5166604984, 0, 0, 0, 27.4},
                         XYZ{24.1, 0, 0, 10.98, 27.16, 0, 3.86, 5.77, 30.93}})
  {
    const XYZ inverse = InvertUnitCell(box);
    const double cutoff = 9.0;
    for (const double cells : {0., 1., 300., 1.e6})
      for (int k = 0; k < 3; ++k)
        for (int step = -40; step <= 40; ++step)
        {
          // At the cutoff along the normal of a face of the cell, where the fractional bound is sharp.
          const double length = std::hypot(inverse[k], inverse[k + 3], inverse[k + 6]);
          const double distance = cutoff + step * eps * box[0], start = 0.01 * step;
          XYZ xyz;
          appendWater(xyz, start, 2 * start, -start);
          appendWater(xyz, start + distance * inverse[k] / length, 2 * start + distance * inverse[k + 3] / length,
                      -start + distance * inverse[k + 6] / length);
          for (std::size_t axis = 0; axis < 3; ++axis)
          {
            shift(xyz, 0, axis, cells * (box[axis] - box[axis + 3]));
            shift(xyz, 1, axis, cells * (box[axis + 6] - box[axis]));
          }
          const std::vector<std::size_t> first{0, 3}, local{1, 1};
          systools::FixMonomerCoordinates(xyz, box, inverse, {3, 3}, first);
          for (std::size_t c = 0; c < 3; ++c)
            for (std::size_t m = 0; m < 2; ++m)
              check(std::abs(inverse[c] * xyz[9 * m] + inverse[c + 3] * xyz[9 * m + 1] +
                             inverse[c + 6] * xyz[9 * m + 2]) < 0.5 + 1e-12,
                    "MBX left a first atom outside the central cell");
          std::vector<std::size_t> native;
          systools::AddClusters(2, cutoff, {0, 1}, 2, true, box, inverse, xyz, first, local, {1, 2, 3, 4, 5, 6}, native,
                                false);
          if (native.empty()) continue;
          ++taken;
          check(raspa_water_clusters::NearbyOxygen(box, inverse, cutoff)(xyz, 0, 1), "a water of MBX was filtered out");
          check(raspa_co2_clusters::candidateCenters(xyz, 1, cutoff, inverse).size() == 2,
                "a CO2 of MBX was filtered out");
        }
  }
  check(taken > 100, "no pairs at the cutoff");
}

void checkIncidentList()
{
  const XYZ box{25., 0, 0, 0, 25., 0, 0, 0, 25.};
  XYZ xyz;
  // Across the x boundary these form a triangle and an open wedge. A second
  // changed water exercises union and deduplication of incident triples.
  for (const auto& p : std::array<std::array<double, 3>, 6>{
           {{11.7, 0, 0}, {-10.1, 0.2, 0}, {-6.2, -0.1, 0}, {10.1, 2.1, 0}, {-9.5, 2.4, 1.}, {1.7, 0.4, 2.}}})
    appendWater(xyz, p[0], p[1], p[2]);
  const auto n = xyz.size() / 9;
  std::vector<std::size_t> centers(n), first(n), local(n, 1);
  std::vector<int> tags(3 * n);
  std::iota(centers.begin(), centers.end(), 0);
  std::iota(tags.begin(), tags.end(), 1);
  for (std::size_t i = 0; i < n; ++i) first[i] = 3 * i;
  std::vector<bool> changed(n);
  changed[0] = changed[2] = true;
  std::vector<std::size_t> native, incident;
  systools::AddClusters(3, 5., centers, n, true, box, InvertUnitCell(box), xyz, first, local, tags, native, false);
  auto keys = [&](const std::vector<std::size_t>& list)
  {
    std::vector<std::array<std::size_t, 3>> out;
    for (std::size_t i = 0; i < list.size(); i += 3)
      if (changed[list[i]] || changed[list[i + 1]] || changed[list[i + 2]])
        out.push_back({list[i], std::min(list[i + 1], list[i + 2]), std::max(list[i + 1], list[i + 2])});
    std::sort(out.begin(), out.end());
    return out;
  };
  check(raspa_water_clusters::incidentTrimerList(xyz, box, 5., centers, changed, incident),
        "incident list unavailable");
  check(!incident.empty() && keys(native) == keys(incident), "incident center or trimer membership differs");
  xyz[9] = xyz[0] + 5.;
  xyz[10] = xyz[1];
  xyz[11] = xyz[2];
  incident.clear();
  check(!raspa_water_clusters::incidentTrimerList(xyz, box, 5., centers, changed, incident) && incident.empty(),
        "cutoff tie must use the native list");
}

void checkAdsorptionTrimers(bool gpu)
{
  // A short H2O triangle crosses the tilted b face of a rigid framework.
  const XYZ box{28, 0, 0, -12, 24, 0, 0, 0, 26};
  raspa_water_clusters::TrimerCache cache;
  std::size_t updates = 0, rebuilds = 0;
  const auto compare = [&](const XYZ& xyz)
  {
    std::array<bblock::System, 3> systems;
    for (auto& system : systems)
    {
      for (std::size_t i = 0; i < xyz.size(); i += 9)
        system.AddMonomer(XYZ(xyz.begin() + i, xyz.begin() + i + 9), {"O", "H", "H"}, "h2o", 1, 1 + i / 3);
      system.SetUpFromJson(std::string(
          R"({"MBX":{"twobody_cutoff":9.0,"threebody_cutoff":5.0,"ignore_2b_poly":[],"ignore_3b_poly":[]}})"));
      system.SetExternalChargesAndPositions({0.5, -0.5}, {5., 5., 5., 9., 5., 5.}, {1, 1}, {1001, 1002});
      system.SetPBC(box);
      check(raspa_water_clusters::supported(system), "framework water cache unavailable");
      system.OneBodyEnergy(false);
    }
    const auto reference = systems[0].ThreeBodyEnergy(false);
    const auto local = cache.evaluate(systems[1], updates, rebuilds, gpu, true);
    check(std::abs(reference - local) < 1.e-9, "adsorbed water 3B differs from native MBX");
    raspa_water_clusters::TrimerCache fresh;
    std::size_t ignored = 0, cold = 0;
    check(local == fresh.evaluate(systems[2], ignored, cold, gpu, true), "3B sum depends on population history");
  };
  XYZ waters;
  appendWater(waters, 0., 0., 0.);
  compare(waters);
  appendWater(waters, 2.8, 0., 0.);
  compare(waters);
  appendWater(waters, -10.6, 26.6, 0.);
  compare(waters);
  appendWater(waters, 4.2, 2.8, 0.1);
  compare(waters);
  auto trial = waters;
  trial.erase(trial.begin() + 9, trial.begin() + 18);
  compare(trial);
  compare(waters);  // reject deletion
  shift(waters, 2, 1, 0.15);
  compare(waters);
  check(updates >= 5 && rebuilds == 1 && cache.oldTermsReused && cache.unchangedTermsRetained,
        "insertion or deletion bypassed water trimer reuse");
}

void run(XYZ base, const std::vector<double>& box, bool large, bool gpuRebuilds, bool trimerCache, bool gpuTrimers)
{
  std::array<bblock::System, 2> systems;
  for (auto& system : systems)
  {
    for (std::size_t i = 0; i < base.size(); i += 9)
      system.AddMonomer(XYZ(base.begin() + i, base.begin() + i + 9), {"O", "H", "H"}, "h2o", 1, 1 + i / 3);
    system.SetUpFromJson(std::string(
        R"({"MBX":{"twobody_cutoff":9.0,"threebody_cutoff":5.0,"ignore_2b_poly":[],"ignore_3b_poly":[]}})"));
    system.SetPBC(box);
    check(raspa_water_clusters::supported(system), "supported water geometry refused");
  }
  std::array<raspa_water_clusters::Cache, 2> caches;
  raspa_water_clusters::TrimerCache trimers, cpuTrimers;
  std::size_t canonicalUpdates = 0, canonicalRebuilds = 0;
  double maxCpuLedgerError = 0.0, maxDifferenceError = 0.0, lastGpu = 0.0, lastCpu = 0.0;
  std::size_t updates = 0, rebuilds = 0, comparisons = 0;
  std::size_t gpuRebuildCalls = 0, gpuRebuildDimers = 0;
  raspa_water_clusters::GPURebuildCounters gpuCounters{gpuRebuildCalls, gpuRebuildDimers};
  std::array<double, 2> largest{}, nativeTime{}, clusterTime{};
  using Clock = std::chrono::steady_clock;
  auto compare = [&](const XYZ& xyz)
  {
    for (auto& system : systems)
    {
      system.SetRealXyz(xyz);
      system.SetPBC(box);
      system.OneBodyEnergy(false);
    }
    for (std::size_t order : {2u, 3u})
    {
      const std::size_t k = order - 2;
      const auto start = Clock::now();
      const double ref = order == 2 ? systems[0].TwoBodyEnergy(false) : systems[0].ThreeBodyEnergy(false);
      const auto middle = Clock::now();
      const double local = trimerCache && order == 3 ? trimers.evaluate(systems[1], updates, rebuilds, gpuTrimers)
                                                     : caches[k].evaluate(systems[1], order, updates, rebuilds, false,
                                                                          gpuRebuilds ? &gpuCounters : nullptr);
      const auto end = Clock::now();
      nativeTime[k] += std::chrono::duration<double>(middle - start).count();
      clusterTime[k] += std::chrono::duration<double>(end - middle).count();
      if (trimerCache && order == 3)
      {
        // Starting with an empty ledger must give the same scalar as arriving at
        // these coordinates by incremental updates and trial rollback.
        raspa_water_clusters::TrimerCache fresh;
        std::size_t freshUpdates = 0, freshRebuilds = 0;
        const double rebuilt = fresh.evaluate(systems[1], freshUpdates, freshRebuilds, gpuTrimers);
        check(rebuilt == local, "path-dependent trimer ledger total");
        if (gpuTrimers)
        {
          const double cpu = cpuTrimers.evaluate(systems[1], canonicalUpdates, canonicalRebuilds);
          maxCpuLedgerError = std::max(maxCpuLedgerError, std::abs(local - cpu));
          if (comparisons)
            maxDifferenceError = std::max(maxDifferenceError, std::abs((local - lastGpu) - (cpu - lastCpu)));
          lastGpu = local;
          lastCpu = cpu;
          check(maxCpuLedgerError < 1.e-8 && maxDifferenceError < 1.e-8, "CPU/GPU trimer ledger mismatch");
        }
      }
      const double error = std::abs(ref - local);
      largest[k] = std::max(error, largest[k]);
      if (!(error <= 1.e-8))
      {
        std::cerr << std::setprecision(17) << order << "B native=" << ref << " local=" << local << "\n";
        throw std::runtime_error("water cluster energy mismatch (kcal/mol)");
      }
    }
    ++comparisons;
  };
  compare(base);
  auto moved = base;
  // The first monomer can be the endpoint of a wedge whose other endpoint lies beyond its own cutoff.
  shift(moved, 0, 0, 0.32);
  compare(moved);
  auto other = base;
  shift(other, 2, 1, 0.24);
  compare(other);  // reject the previous trial
  compare(base);
  auto crossing = base;
  shift(crossing, 0, 0, box[0] - 0.73);
  compare(crossing);
  // Change orientation about O. This does not move the neighbor-list center.
  auto rotated = crossing;
  for (std::size_t k : {3u, 6u})
  {
    double x = crossing[k] - crossing[0], y = crossing[k + 1] - crossing[1];
    rotated[k] = crossing[0] + 0.8 * x - 0.6 * y;
    rotated[k + 1] = crossing[1] + 0.6 * x + 0.8 * y;
  }
  compare(rotated);
  auto multiple = rotated;
  shift(multiple, 0, 2, 0.11);
  shift(multiple, 1, 2, 0.09);
  const auto previous = rebuilds;
  compare(multiple);
  check(rebuilds == previous + (trimerCache ? 1u : 2u), "unexpected number of multi-water term rebuilds");
  compare(rotated);  // roll back the multi-water trial after its full rebuild
  check(!gpuRebuilds || (gpuRebuildCalls == 2 && gpuRebuildDimers > 0), "missing full GPU dimer evaluation");
  if (!large)
  {
    for (std::size_t i = 0; i < 45; ++i)
    {
      shift(multiple, i % (base.size() / 9), i % 3, (i % 2 ? 1 : -1) * 0.017);
      compare(multiple);
    }
    check(rebuilds >= (trimerCache ? 4u : 6u), "native rebase missing");
    if (trimerCache)
    {
      auto changed = box;
      changed[0] += 0.3;
      const auto oldRebuilds = rebuilds;
      for (auto& system : systems) system.SetPBC(changed);
      auto checkThree = [&]
      {
        const double native = systems[0].ThreeBodyEnergy(false);
        const double cached = trimers.evaluate(systems[1], updates, rebuilds, gpuTrimers);
        check(std::abs(native - cached) < 1e-8, "cache invalidation changed trimer energy");
      };
      checkThree();
      for (auto& system : systems) system.Set3bCutoff(3.9);
      checkThree();
      check(rebuilds == oldRebuilds + 2, "cell or cutoff change reused trimer energies");
    }
    auto unsupported = box;
    unsupported[3] = 0.2;
    systems[0].SetPBC(unsupported);
    check(raspa_water_clusters::supported(systems[0]), "skew cell rejected despite adequate plane spacings");
    unsupported[4] = 17.9;
    systems[0].SetPBC(unsupported);
    check(!raspa_water_clusters::supported(systems[0]), "overlapping periodic search spheres");
  }
  check(updates >= 8, "local updates unused");
  if (trimerCache)
    check(trimers.oldTermsReused && trimers.newTermsEvaluated && trimers.fullRebuildTerms, "unused trimer ledger");
  std::cout << std::setprecision(12) << "waters=" << base.size() / 9 << " configurations=" << comparisons
            << " local_term_updates=" << updates << " native_term_rebuilds=" << rebuilds
            << " fresh_trimer_replays=" << (trimerCache ? comparisons : 0)
            << " old_trimers_reused=" << trimers.oldTermsReused
            << " untouched_trimers_retained=" << trimers.unchangedTermsRetained
            << " max_canonical_cpu_3b_error=" << maxCpuLedgerError
            << " max_canonical_trial_delta_error=" << maxDifferenceError
            << " new_trimers_evaluated=" << trimers.newTermsEvaluated
            << " full_rebuild_trimers=" << trimers.fullRebuildTerms << " gpu_2b_rebuilds=" << gpuRebuildCalls
            << " gpu_rebuild_dimers=" << gpuRebuildDimers << " max_abs_2b_kcal_mol=" << largest[0]
            << " max_abs_3b_kcal_mol=" << largest[1] << " native_2b_s=" << nativeTime[0]
            << " local_2b_s=" << clusterTime[0] << " native_3b_s=" << nativeTime[1] << " local_3b_s=" << clusterTime[1]
            << "\n";
}
}  // namespace

#if defined(RASPA_TEST_WATER_TRIMER_CUDA)
extern "C" void mbx_gpu_pme_require_device();
#endif

int main(int argc, char** argv)
{
  checkIncidentList();
  checkDriftedMolecules();
  const bool gpuRebuilds = argc > 1 && std::string(argv[1]) == "--gpu-rebuilds";
  const bool gpuTrimers = argc > 1 && std::string(argv[1]) == "--gpu-water-trimers";
#if defined(RASPA_TEST_WATER_TRIMER_CUDA)
  if (gpuTrimers)
  {
    try
    {
      mbx_gpu_pme_require_device();
    }
    catch (const std::exception& e)
    {
      std::cerr << e.what() << "\n";
      return 77;
    }
  }
#endif
  checkAdsorptionTrimers(gpuTrimers);
  const bool trimerCache = gpuTrimers || (argc > 1 && std::string(argv[1]) == "--trimer-cache");
  const int source = (gpuRebuilds || trimerCache) ? 2 : 1;
  if (argc == source + 1)
  {
    // Optional native-energy comparison for an existing RASPA orthorhombic water restart.
    std::ifstream file(argv[source]);
    nlohmann::json restart;
    file >> restart;
    XYZ xyz;
    for (const auto& atom : restart.at("h2o"))
      for (double coordinate : atom.get<std::array<double, 3>>()) xyz.push_back(coordinate);
    const auto& cell = restart.at("SimulationBox");
    check(cell.at("angle-alpha") == 90. && cell.at("angle-beta") == 90. && cell.at("angle-gamma") == 90.,
          "expected an orthogonal cell");
    run(std::move(xyz), {cell.at("length-a"), 0, 0, 0, cell.at("length-b"), 0, 0, 0, cell.at("length-c")}, true,
        gpuRebuilds, trimerCache, gpuTrimers);
  }
  else
  {
    XYZ xyz;
    // Across x=0/24 the four monomers form an open wedge, a triangle, and a dimer at the cutoff.
    appendWater(xyz, 22.9, 2.0, 2.1);
    appendWater(xyz, 2.1, 2.0, 2.1);
    appendWater(xyz, 6.95, 2.0, 2.1);
    appendWater(xyz, 0.7, 4.9, 2.1);
    appendWater(xyz, 13.96, 2.0, 2.1);
    run(std::move(xyz), {24, 0, 0, 0, 24, 0, 0, 0, 24}, false, gpuRebuilds, trimerCache, gpuTrimers);
  }
}
