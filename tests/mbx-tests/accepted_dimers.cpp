#include <iomanip>
#include <iostream>

#include "../../src/raspakit/mbx/accepted_pair_pip.hpp"

// Compare native MBX dimer energies and check that rejected sibling proposals,
// box image crossings, population changes and cell invalidation leave no stale rows.
using Vec = std::vector<double>;
void compare(bool water, bool gpu)
{
  Vec cell = water ? Vec{27, 0, 0, 0, 27, 0, 0, 0, 27} : Vec{32, 0, 0, -16, 27.7128129211, 0, 0, 0, 27};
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
                     water ? std::vector<std::string>{"O", "H", "H"} : std::vector<std::string>{"C", "O", "O"},
                     water ? "h2o" : "co2", 1, 1 + j / 3);
      s.SetUpFromJson(config);
      s.SetPBC(cell);
      s.OneBodyEnergy(false);
    }
    const double ref = sys[0].TwoBodyEnergy(false), val = cache.evaluate(sys[1], water, gpu);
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
  if (!cache.updates || !cache.hits || !cache.rebuilds || cache.fallbacks || !cache.oldPairsReused ||
      !cache.newPairsEvaluated || (gpu && !cache.gpuUpdates))
    throw std::runtime_error("PIP route coverage");
  std::cout << std::setprecision(10) << (water ? "water" : "co2") << " gpu=" << gpu << " states=" << count
            << " max_abs_kcal_mol=" << maxError << " local_updates=" << cache.updates
            << " old_pairs=" << cache.oldPairsReused << "\n";
}
int main(int argc, char** argv)
{
  const bool gpu = argc > 1 && std::string(argv[1]) == "gpu";
  compare(true, gpu);
  compare(false, gpu);
}
