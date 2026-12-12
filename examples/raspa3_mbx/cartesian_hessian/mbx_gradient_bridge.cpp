// Private MBX system for Cartesian derivatives. No simulation state is shared.
#include "bblock/system.h"
#include "io_tools/read_nrg.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
struct Model
{
  std::vector<bblock::System> systems;
  std::size_t natoms = 0;
};
thread_local std::string error;
}  // namespace

extern "C" const char* mbx_cartesian_error() { return error.c_str(); }

extern "C" void* mbx_cartesian_open(const char* nrg, const char* json, const double* box, std::size_t* natoms)
{
  try
  {
    auto m = std::make_unique<Model>();
    std::ifstream structure(nrg), settings(json);
    if (!structure || !settings) throw std::runtime_error("Cannot open the NRG or MBX settings file");
    tools::ReadNrg(nrg, m->systems);
    if (m->systems.size() != 1) throw std::runtime_error("Specify exactly one MBX system");
    auto& s = m->systems.front();
    s.SetUpFromJson(std::string(std::istreambuf_iterator<char>(settings), {}));
    if (box) s.SetPBC(std::vector<double>(box, box + 9));
    m->natoms = s.GetNumRealSites();
    if (!m->natoms) throw std::runtime_error("No real atoms in system");
    *natoms = m->natoms;
    return m.release();
  }
  catch (const std::exception& e)
  {
    error = e.what();
    return nullptr;
  }
}

extern "C" int mbx_cartesian_get_positions(void* handle, double* xyz)
{
  try
  {
    auto& m = *static_cast<Model*>(handle);
    auto q = m.systems.front().GetRealXyz();
    if (q.size() != 3 * m.natoms) throw std::runtime_error("Unexpected MBX real coordinate dimension");
    std::copy(q.begin(), q.end(), xyz);
    return 0;
  }
  catch (const std::exception& e) { error = e.what(); return 1; }
}

extern "C" int mbx_cartesian_energy_gradient(void* handle, const double* xyz, double* energy, double* gradient)
{
  try
  {
    auto& m = *static_cast<Model*>(handle);
    auto& s = m.systems.front();
    s.SetRealXyz(std::vector<double>(xyz, xyz + 3 * m.natoms));
    s.ResetDipoleHistory();
    *energy = s.Energy(true);
    const auto g = s.GetRealGrads();
    if (g.size() != 3 * m.natoms || !std::isfinite(*energy) ||
        !std::all_of(g.begin(), g.end(), [](double x) { return std::isfinite(x); }))
      throw std::runtime_error("Invalid native energy or real-atom gradient");
    std::copy(g.begin(), g.end(), gradient);
    return 0;
  }
  catch (const std::exception& e) { error = e.what(); return 1; }
}

extern "C" void mbx_cartesian_close(void* handle) { delete static_cast<Model*>(handle); }
