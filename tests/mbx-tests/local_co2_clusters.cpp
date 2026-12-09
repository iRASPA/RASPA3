// Check native energy and reversibility for the MB-nrg CO2 dimer/trimer MC cache.
#include "../../src/raspakit/mbx/local_co2_clusters.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Coordinates = std::vector<double>;

void append(Coordinates& xyz, double x, double y, double z, double nx, double ny)
{
  xyz.insert(xyz.end(), {x, y, z, x + 1.16 * nx, y + 1.16 * ny, z, x - 1.16 * nx, y - 1.16 * ny, z});
}

void run(const Coordinates& box, Coordinates bulk = {})
{
  const std::string settings =
      R"({"MBX":{"twobody_cutoff":9,"threebody_cutoff":6,"ignore_2b_poly":[],"ignore_3b_poly":[]}})";
  raspa_co2_clusters::Cache cache;
  std::size_t updates = 0, rebuilds = 0, comparisons = 0;
  std::array<double, 2> maxError{}, maxAbsoluteNative{};
  auto compare = [&](const Coordinates& xyz)
  {
    std::array<bblock::System, 2> systems;
    for (auto& system : systems)
    {
      for (std::size_t i = 0; i < xyz.size(); i += 9)
        system.AddMonomer(Coordinates(xyz.begin() + i, xyz.begin() + i + 9), {"C", "O", "O"}, "co2", 1, 1 + i / 3);
      system.SetUpFromJson(settings);
      system.SetPBC(box);
      if (!raspa_co2_clusters::supported(system)) throw std::runtime_error("expected supported CO2 cell");
      system.OneBodyEnergy(false);
    }
    for (std::size_t order : {2u, 3u})
    {
      double native = order == 2 ? systems[0].TwoBodyEnergy(false) : systems[0].ThreeBodyEnergy(false);
      maxAbsoluteNative[order - 2] = std::max(maxAbsoluteNative[order - 2], std::abs(native));
      double got = cache.evaluate(systems[1], order, updates, rebuilds);
      maxError[order - 2] = std::max(maxError[order - 2], std::abs(got - native));
      if (!(std::abs(got - native) < 1e-8))
      {
        std::cerr << std::setprecision(16) << order << "B " << native << " vs. " << got << " configuration "
                  << comparisons << "\n";
        throw std::runtime_error("CO2 cluster energy mismatch (kcal/mol)");
      }
    }
    ++comparisons;
  };
  Coordinates base;
  // Across a cell boundary the first three CO2 form an open two-edge trimer.
  append(base, -2.9, 1.1, 0.4, 1, 0);
  append(base, 0.55, 1.4, 0.7, 0, 1);
  append(base, 4.5, 0.8, 0.9, 0.6, 0.8);
  append(base, -1.3, 4.7, 1.9, 0, 1);
  append(base, 9.4, -3.3, 4.2, 0.8, 0.6);
  const bool isBulk = !bulk.empty();
  if (isBulk) base = std::move(bulk);
  compare(base);
  auto rotated = base;
  rotated[3] = rotated[0];
  rotated[4] = rotated[1] + 1.16;
  rotated[5] = rotated[2];
  rotated[6] = rotated[0];
  rotated[7] = rotated[1] - 1.16;
  rotated[8] = rotated[2];
  compare(rotated);
  compare(base);  // reverse or rejected proposal
  auto crossing = base;
  for (int i = 0; i < 3; ++i)
  {
    for (int k = 0; k < 3; ++k) crossing[3 * i + k] += box[3 + k];
    crossing[3 * i] -= 0.97;
  }
  compare(crossing);  // PBC and cutoff exit
  auto removed = crossing;
  removed.erase(removed.begin() + 9, removed.begin() + 18);
  compare(removed);
  compare(crossing);  // reinsertion in the middle restores the original tuple order
  Coordinates added = crossing;
  append(added, 2.2, -3.7, -1.2, 0, 1);
  compare(added);
  compare(crossing);
  for (std::size_t j = 0; j < (isBulk ? 4 : 40); ++j)
  {
    const std::size_t index = 9 * (j % 5);
    for (std::size_t k = 0; k < 3; ++k) crossing[index + 3 * k + j % 3] += 0.065;
    compare(crossing);
  }
  compare(Coordinates(base.begin(), base.begin() + 9));
  compare(Coordinates(base.begin(), base.begin() + 18));
  if (!isBulk)
  {
    cache = {};
    auto endpoint = base;
    const auto nativeBefore = rebuilds;
    for (int j = 0; j < 5; ++j)
    {
      // Distinct multichange endpoints never need individual scalar polynomials in the cache.
      for (std::size_t atom = 0; atom < endpoint.size() / 3; ++atom) endpoint[3 * atom] += .006 * (atom / 3 + 1);
      compare(endpoint);
    }
    if (rebuilds != nativeBefore + 10) throw std::runtime_error("multi-molecule endpoints did not use native MBX");
    for (const auto& history : cache.states)
      for (const auto& snapshot : history)
        if (!snapshot.clusters.empty()) throw std::runtime_error("unneeded individual cluster storage");
    // Each proposed sibling is rejected. The unchanged parent must survive beyond the three-entry history.
    const auto changesBefore = updates;
    for (std::size_t molecule = 0; molecule < 5; ++molecule)
    {
      auto sibling = endpoint;
      for (std::size_t atom = 0; atom < 3; ++atom) sibling[9 * molecule + 3 * atom + 1] += .017;
      compare(sibling);
    }
    if (updates != changesBefore + 8 || rebuilds != nativeBefore + 12)
      throw std::runtime_error("rejected siblings lost their common reference or failed to activate the local cache");
  }
  if (updates < 12 || rebuilds < 2) throw std::runtime_error("missing local updates or cold rebuild");
  if (!(maxAbsoluteNative[1] > 1.e-10)) throw std::runtime_error("missing nonzero native 3B coverage");
  std::cout << std::setprecision(12) << "molecules=" << base.size() / 9 << " configurations=" << comparisons
            << " updates=" << updates << " rebuilds=" << rebuilds << " max_2b_kcal_mol=" << maxError[0]
            << " max_3b_kcal_mol=" << maxError[1] << " max_abs_native_3b=" << maxAbsoluteNative[1] << "\n";
}

int main(int argc, char** argv)
{
  if (argc == 3)
  {
    nlohmann::json coordinates, metadata;
    std::ifstream(argv[1]) >> coordinates;
    std::ifstream(argv[2]) >> metadata;
    Coordinates xyz, box;
    for (const auto& vector : coordinates.at("co2"))
      for (double value : vector) xyz.push_back(value);
    for (const auto& vector : metadata.at("cell_A"))
      for (double value : vector) box.push_back(value);
    run(box, std::move(xyz));
    return 0;
  }
  run({35, 0, 0, 0, 32, 0, 0, 0, 33});
  run({35, 0, 0, -17.5, 30.31088913245535, 0, 0, 0, 33});
}
