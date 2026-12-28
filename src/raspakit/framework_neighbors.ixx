module;

export module framework_neighbors;

import std;
import atom;
import double3;
import double3x3;
import simulationbox;

// Fractional bins are at least one cutoff wide along each face normal. In a narrow cell
// the stencil visits each periodic bin once, even when both neighbours wrap to the same bin.
export struct FrameworkBins
{
  std::vector<std::size_t> head, next;
};

export template <typename Visit>
void forEachFrameworkNeighbor(std::span<const Atom> atoms, const SimulationBox& box, double cutoff, Visit visit,
                              FrameworkBins& bins)
{
  if (atoms.empty() || cutoff <= 0.0) return;
  const double3 widths = box.perpendicularWidths();
  const double limit = std::ceil(2.0 * std::cbrt(static_cast<double>(atoms.size())));
  const auto count = [&](double width) { return static_cast<int>(std::clamp(width / cutoff, 1.0, limit)); };
  const int nx = count(widths.x), ny = count(widths.y), nz = count(widths.z);
  const auto index = [&](int x, int y, int z)
  {
    const auto wrap = [](int v, int n) { return static_cast<std::size_t>((v + n) % n); };
    return (wrap(x, nx) * static_cast<std::size_t>(ny) + wrap(y, ny)) * static_cast<std::size_t>(nz) + wrap(z, nz);
  };
  const auto bin = [](double s, int n) { return std::min(n - 1, static_cast<int>((s - std::floor(s)) * n)); };
  const std::size_t n = atoms.size();
  auto& [head, next] = bins;
  head.assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz), n);
  next.resize(n);
  // Insert after visiting, so each unordered pair appears only once.
  for (std::size_t j = 0; j < n; ++j)
  {
    const double3 s = box.inverseCell * atoms[j].position;
    const int x = bin(s.x, nx), y = bin(s.y, ny), z = bin(s.z, nz);
    for (int a = -1; a < std::min(2, nx - 1); ++a)
      for (int b = -1; b < std::min(2, ny - 1); ++b)
        for (int c = -1; c < std::min(2, nz - 1); ++c)
          for (std::size_t i = head[index(x + a, y + b, z + c)]; i != n; i = next[i])
            visit(i, j);
    next[j] = std::exchange(head[index(x, y, z)], j);
  }
}

// Cache geometry only. Exclusions, charges and special pairs always come from
// the current host, including when a worker switches to another simulation.
export struct FrameworkVerletList
{
  static constexpr double skin = 0.8;
  FrameworkBins bins;
  std::vector<std::array<std::uint32_t, 2>> pairs;
  std::vector<double3> reference;
  SimulationBox savedBox;
  double savedCutoff{};
  bool valid{};

  bool reusable(std::span<const Atom> atoms, const SimulationBox& box, double cutoff) const
  {
    if (!valid || atoms.size() != reference.size() || cutoff != savedCutoff || box.type != savedBox.type ||
        box.cell != savedBox.cell || box.inverseCell != savedBox.inverseCell) return false;
    for (std::size_t i = 0; i < reference.size(); ++i)
    {
      const double3 dr = atoms[i].position - reference[i];
      if (!(double3::dot(dr, dr) < 0.25 * skin * skin)) return false;
    }
    return true;
  }

  template <typename Visit>
  void visitPairs(std::span<const Atom> atoms, const SimulationBox& box, double cutoff, Visit visit)
  {
    if (reusable(atoms, box, cutoff))
    {
      for (const auto& pair : pairs) visit(pair[0], pair[1]);
      return;
    }
    valid = false;
    pairs.clear();
    const double radius = cutoff + skin;
    const double range2 = box.minimumImageRangeSquared();
    const bool multipleImages = box.type == SimulationBox::Type::Triclinic && radius * radius > range2;
    // Bound storage even if the cutoff scales with the whole cell. On
    // overflow finish the current pass by streaming and retain no list.
    const std::size_t limit = 512 * atoms.size();
    bool overflow = atoms.size() > std::numeric_limits<std::uint32_t>::max();
    forEachFrameworkNeighbor(atoms, box, radius, [&](std::size_t i, std::size_t j)
    {
      const double3 dr = atoms[i].position - atoms[j].position;
      // A skew cell can have a second image inside the skin even when
      // the rounded fractional image is outside it.
      if (multipleImages)
      {
        if (box.shortestImageDistanceSquared(dr, range2) >= radius * radius) return;
      }
      else
      {
        const double3 wrapped = box.applyPeriodicBoundaryConditions(dr);
        if (double3::dot(wrapped, wrapped) >= radius * radius) return;
      }
      visit(i, j);
      if (pairs.size() == limit) overflow = true;
      if (!overflow) pairs.push_back({static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(j)});
    }, bins);
    if (overflow)
    {
      pairs.clear();
      return;
    }
    reference.resize(atoms.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) reference[i] = atoms[i].position;
    savedBox = box;
    savedCutoff = cutoff;
    valid = true;
  }
};

// One per worker, shared by all derivative orders. Never copied or archived with the simulation.
export inline FrameworkVerletList& frameworkVerletList()
{
  thread_local FrameworkVerletList list;
  return list;
}
