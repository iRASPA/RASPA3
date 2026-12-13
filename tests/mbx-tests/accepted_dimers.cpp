#include <iomanip>
#include <iostream>

#include "../../src/raspakit/mbx/accepted_pair_pip.hpp"

// Compare native MBX dimer energies and check that rejected sibling proposals,
// box image crossings, population changes and cell invalidation leave no stale rows.
using Vec = std::vector<double>;
using raspa_pair_pip::Model;
void compare(Model model, bool gpu, bool compact, bool linear, bool list, bool sparse, bool skip = false,
             bool compactList = false, bool skewWater = false)
{
  const bool water = model == Model::Water;
  const std::string monomer = water ? "h2o" : (model == Model::CO2CM590 ? "co2cm590" : "co2");
  Vec cell = water && !skewWater ? Vec{27, 0, 0, 0, 27, 0, 0, 0, 27} : Vec{32, 0, 0, -16, 27.7128129211, 0, 0, 0, 27};
  Vec xyz;
  const auto append = [&](Vec& pos, double x, double y, double z)
  {
    if (water)
      pos.insert(pos.end(), {x, y, z, x + .9572, y, z, x - .239987, y + .926627, z});
    else
      pos.insert(pos.end(), {x, y, z, x + 1.16, y, z, x - 1.16, y, z});
  };
  append(xyz, 0, 0, 0);
  append(xyz, 3.8, .2, .1);
  append(xyz, .3, 4.2, -.1);
  append(xyz, 4.8, 3.4, .3);
  append(xyz, -4.2, .5, 0);
  append(xyz, 8.8, 1.1, 0);
  raspa_pair_pip::Cache cache;
  const std::string config =
      R"({"MBX":{"twobody_cutoff":9,"threebody_cutoff":5,"ignore_2b_poly":[],"ignore_3b_poly":[]}})";
  double maxError = 0;
  int count = 0;
  const auto assess = [&](const Vec& pos)
  {
    std::array<bblock::System, 2> sys;
    for (auto& s : sys)
    {
      for (std::size_t j = 0; j < pos.size(); j += 9)
        s.AddMonomer(Vec(pos.begin() + j, pos.begin() + j + 9),
                     water ? std::vector<std::string>{"O", "H", "H"} : std::vector<std::string>{"C", "O", "O"}, monomer,
                     1, 1 + j / 3);
      s.SetUpFromJson(config);
      if (skewWater) s.SetExternalChargesAndPositions({0.5, -0.5}, {5., 5., 5., 9., 5., 5.}, {1, 1}, {1001, 1002});
      s.SetPBC(cell);
      s.OneBodyEnergy(false);
    }
    if (model == Model::CO2CM590 && count == 0)
    {
      if (!raspa_co2_clusters::supported(sys[0], monomer, false) ||
          raspa_co2_clusters::supported(sys[0], monomer, true))
        throw std::runtime_error("Scaled CO2 is eligible only for the dimer PIP");
      if (sys[0].ThreeBodyEnergy(false) != 0.0) throw std::runtime_error("Unexpected native co2cm590 trimer energy");
    }
    const double ref = sys[0].TwoBodyEnergy(false), val = cache.evaluate(sys[1], model, gpu, compact, linear, list,
                                                                         sparse, skip, compactList, skewWater && gpu);
    const double diff = std::abs(val - ref);
    maxError = std::max(maxError, diff);
    if (!(diff <= 1e-8))
    {
      std::cerr << std::setprecision(16) << "state " << count << ": " << val << " vs " << ref << "\n";
      throw std::runtime_error("Native PIP mismatch");
    }
    ++count;
  };
  assess(xyz);
  for (int i = 0; i < 11; i++)
  {
    auto alt = xyz;
    const int mol = i % 6;
    for (int j = 0; j < 3; j++) alt[9 * mol + 3 * j] += .12 + .012 * i;
    assess(alt);
    if (i % 3 == 0)
      xyz = alt;
    else
      assess(xyz);
  }
  Vec inserted = xyz;
  Vec mid;
  append(mid, -1.2, 5.5, 1.0);
  inserted.insert(inserted.begin() + 9, mid.begin(), mid.end());
  assess(inserted);
  assess(xyz);
  assess(inserted);
  Vec deleted = inserted;
  deleted.erase(deleted.begin() + 27, deleted.begin() + 36);
  assess(deleted);
  Vec image = deleted;
  for (int j = 0; j < 3; j++)
    for (int k = 0; k < 3; k++) image[3 * j + k] += cell[3 + k];
  assess(image);
  cell[8] += .13;
  assess(image);
  if (sparse)
  {
    for (int i = 0; i < 110; i++)
    {
      for (int atom = 0; atom < 3; atom++) image[3 * atom + 1] += .00037;
      assess(image);
    }
    if (!cache.rebases || !cache.incrementalUpdates) throw std::runtime_error("No geometry epoch turnover");
  }
  if (linear && (!gpu || !list) && !cache.linearUpdates) throw std::runtime_error("No CPU linear neighbor search");
  if (compactList && !cache.compactUpdates) throw std::runtime_error("No GPU compact dimer evaluation");
  if (skip && !cache.skippedHostRecords) throw std::runtime_error("Host pair records were retained");
  if (list && gpu && !cache.deviceListUpdates) throw std::runtime_error("No GPU neighbor search");
  if (!cache.updates || !cache.hits || !cache.rebuilds || cache.fallbacks ||
      (!(gpu && (list || sparse || skip)) && !cache.oldPairsReused) || !cache.newPairsEvaluated ||
      (gpu && !cache.gpuUpdates))
    throw std::runtime_error("PIP route coverage");
  // Exercise the cutoff equality and both sides separately. The CUDA scan
  // delegates ambiguous floating-point membership to MBX's native tree.
  Vec threshold;
  append(threshold, 0, 0, 0);
  append(threshold, 3.9, .1, 0);
  assess(threshold);
  const double limit = water && compact ? 6.5 : 9.;
  for (double d : {-1.e-5, 0., 1.e-5})
  {
    Vec other;
    append(other, 0, 0, 0);
    append(other, limit + d, 0, 0);
    assess(other);
  }
  std::cout << std::setprecision(10) << monomer << " gpu=" << gpu << " modes=" << compact << linear << list << sparse
            << skip << compactList << " states=" << count << " max_abs_kcal_mol=" << maxError
            << " local_updates=" << cache.updates << " old_pairs=" << cache.oldPairsReused << "\n";
}
#ifdef RASPA_TEST_DIMER_CUDA
extern "C" void mbx_gpu_pme_require_device();
#endif
int main(int argc, char** argv)
{
  const bool gpu = argc > 1 && std::string(argv[1]) == "gpu";
#ifdef RASPA_TEST_DIMER_CUDA
  if (gpu)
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
  // Older companions may supply standard dimers without the scaled model.
  if (!gpu || (raspa_pair_pip::raspa_pair_pip_supports_cm590 && raspa_pair_pip::raspa_pair_pip_supports_cm590()))
    compare(Model::CO2CM590, gpu, true, true, gpu, false);
  compare(Model::Water, gpu, true, true, gpu, false, false, false, true);
  for (Model model : {Model::Water, Model::CO2})
  {
    compare(model, gpu, false, false, false, false);
    compare(model, gpu, true, false, false, false);
    compare(model, gpu, true, true, false, false);
    if (gpu)
    {
      compare(model, true, true, false, true, false);
      compare(model, true, true, true, false, false, true, false);
      compare(model, true, true, true, true, false, true, true);
      compare(model, true, true, true, true, true);
      compare(model, true, true, true, true, true, true, true);
      compare(model, true, false, false, false, true);
    }
  }
}
