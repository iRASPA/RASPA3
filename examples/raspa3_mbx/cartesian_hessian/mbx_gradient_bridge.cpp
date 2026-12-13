// Private MBX system for Cartesian derivatives. No simulation state is shared.
#include "bblock/system.h"
#include "io_tools/read_nrg.h"

#include <algorithm>
#include <array>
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
  // Columns of the orthonormal rotation taking MBX's XAligned frame back to the caller's lab frame.
  std::array<double, 9> frame{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  bool rotated = false;
};
thread_local std::string error;

void alignPeriodicCell(const double* box, std::vector<double>& aligned, std::array<double, 9>& frame, bool& rotated)
{
  // box stores lattice vectors a, b, c consecutively (9 doubles). helPME expects XAligned: ay = az = bz = 0.
  if (box[1] == 0.0 && box[2] == 0.0 && box[5] == 0.0)
  {
    if (!(box[0] > 0.0 && box[4] > 0.0 && box[8] > 0.0))
      throw std::runtime_error("Periodic cell must be finite and right-handed");
    aligned.assign(box, box + 9);
    rotated = false;
    return;
  }
  const auto dot3 = [](const double* u, const double* v) { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; };
  const auto cross3 = [](const double* u, const double* v) -> std::array<double, 3>
  { return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; };
  const double* a = box;
  const double* b = box + 3;
  const double* c = box + 6;
  const double na = std::sqrt(dot3(a, a));
  if (!(na > 0.0) || !std::isfinite(na)) throw std::runtime_error("Periodic cell vector a is degenerate");
  const std::array<double, 3> ex{a[0] / na, a[1] / na, a[2] / na};
  const auto axb = cross3(ex.data(), b);
  const double naxb = std::sqrt(dot3(axb.data(), axb.data()));
  if (!(naxb > 0.0) || !std::isfinite(naxb)) throw std::runtime_error("Periodic cell vectors a and b are collinear");
  const std::array<double, 3> ez{axb[0] / naxb, axb[1] / naxb, axb[2] / naxb};
  const auto ey = cross3(ez.data(), ex.data());
  // frame columns: ex, ey, ez (stored column-major: frame[3*col + row])
  frame = {ex[0], ex[1], ex[2], ey[0], ey[1], ey[2], ez[0], ez[1], ez[2]};
  const double bx = dot3(ex.data(), b), by = dot3(ey.data(), b);
  const double cx = dot3(ex.data(), c), cy = dot3(ey.data(), c), cz = dot3(ez.data(), c);
  if (!(na > 0.0 && by > 0.0 && cz > 0.0) || !std::isfinite(cz))
    throw std::runtime_error("Periodic cell must be finite and right-handed");
  aligned = {na, 0.0, 0.0, bx, by, 0.0, cx, cy, cz};
  rotated = true;
}

void rotateToAligned(const std::array<double, 9>& frame, const double* in, std::vector<double>& out, std::size_t natoms)
{
  out.resize(3 * natoms);
  for (std::size_t i = 0; i < natoms; ++i)
  {
    const double* v = in + 3 * i;
    out[3 * i + 0] = frame[0] * v[0] + frame[1] * v[1] + frame[2] * v[2];
    out[3 * i + 1] = frame[3] * v[0] + frame[4] * v[1] + frame[5] * v[2];
    out[3 * i + 2] = frame[6] * v[0] + frame[7] * v[1] + frame[8] * v[2];
  }
}

void rotateToLab(const std::array<double, 9>& frame, const double* in, double* out, std::size_t natoms)
{
  for (std::size_t i = 0; i < natoms; ++i)
  {
    const double* v = in + 3 * i;
    out[3 * i + 0] = frame[0] * v[0] + frame[3] * v[1] + frame[6] * v[2];
    out[3 * i + 1] = frame[1] * v[0] + frame[4] * v[1] + frame[7] * v[2];
    out[3 * i + 2] = frame[2] * v[0] + frame[5] * v[1] + frame[8] * v[2];
  }
}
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
    m->natoms = s.GetNumRealSites();
    if (!m->natoms) throw std::runtime_error("No real atoms in system");
    if (box)
    {
      std::vector<double> alignedBox;
      alignPeriodicCell(box, alignedBox, m->frame, m->rotated);
      if (m->rotated)
      {
        const auto lab = s.GetRealXyz();
        std::vector<double> alignedCoords;
        rotateToAligned(m->frame, lab.data(), alignedCoords, m->natoms);
        s.SetRealXyz(alignedCoords);
      }
      s.SetPBC(alignedBox);
    }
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
    if (m.rotated)
      rotateToLab(m.frame, q.data(), xyz, m.natoms);
    else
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
    if (m.rotated)
    {
      std::vector<double> alignedCoords;
      rotateToAligned(m.frame, xyz, alignedCoords, m.natoms);
      s.SetRealXyz(alignedCoords);
    }
    else
      s.SetRealXyz(std::vector<double>(xyz, xyz + 3 * m.natoms));
    s.ResetDipoleHistory();
    *energy = s.Energy(true);
    const auto g = s.GetRealGrads();
    if (g.size() != 3 * m.natoms || !std::isfinite(*energy) ||
        !std::all_of(g.begin(), g.end(), [](double x) { return std::isfinite(x); }))
      throw std::runtime_error("Invalid native energy or real-atom gradient");
    if (m.rotated)
      rotateToLab(m.frame, g.data(), gradient, m.natoms);
    else
      std::copy(g.begin(), g.end(), gradient);
    return 0;
  }
  catch (const std::exception& e) { error = e.what(); return 1; }
}

extern "C" void mbx_cartesian_close(void* handle) { delete static_cast<Model*>(handle); }
