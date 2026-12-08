// Exercise the native influence setup used by the full GPU solver without launching any CUDA work.
#include "potential/electrostatics/mbx_full_solver.hpp"

int main(int argc, char** argv)
{
  if (argc != 2) return 1;
  if (std::strcmp(argv[1], "default") == 0)
    unsetenv("MBX_GPU_FULL_SETUP_REUSE");
  else
    setenv("MBX_GPU_FULL_SETUP_REUSE", argv[1], 1);
  mbx_full_electrostatics::MeshCache cache;
  std::vector<double> abc{20., 20., 20., 90., 90., 90.};
  const std::vector<int> requested{18, 20, 24};
  for (int i = 0; i < 4; ++i)
  {
    if (i == 2) abc[0] = 20.1;
    mbx_full_electrostatics::Mesh native;
    auto* sample = cache.acquire(abc, .4, 1., 6, requested);
    if (!native.prepare(abc, .4, 1., 6, requested) || !sample) return 2;
    const auto& grid = native.grid;
    const size_t count = size_t(grid[1]) * (grid[0] / 2 + 1) * grid[2];
    if (sample->grid != grid || std::memcmp(sample->influence(), native.influence(), count * sizeof(double)) != 0)
      return 3;
  }
  setenv("MBX_GPU_FULL_SETUP_REUSE", "typo", 1);
  try
  {
    cache.acquire(abc, .4, 1., 6, requested);
    return 4;
  }
  catch (const std::invalid_argument&)
  {
  }
}
