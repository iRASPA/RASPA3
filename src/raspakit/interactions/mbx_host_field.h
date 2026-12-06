#pragma once

// RASPA uses the double-precision FFTW transform provided by MBX's helPME.
#ifndef HAVE_FFTWD
#define HAVE_FFTWD 1
#endif
#include "potential/electrostatics/helpme.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace MBXHost
{
using Vec = std::array<double, 3>;
using Values = std::array<double, 4>;
using PME = helpme::PMEInstance<double>;
inline double dot(const Vec& a, const Vec& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline Vec cross(const Vec& a, const Vec& b)
{
  return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
}

class Field
{
 public:
  // The caller checks X-alignment, cell heights and the periodic electrostatic parameters.
  Field(const std::vector<double>& box, std::vector<double> xyz, std::vector<double> q, double alpha,
        double density, int order, double cutoff)
      : xyz_(std::move(xyz)), charges_(std::move(q)), alpha_(alpha), order_(order), cutoff2_(cutoff*cutoff)
  {
    for (int i = 0; i < 3; ++i)
      std::copy_n(box.begin() + 3*i, 3, lattice_[i].begin());
    const double volume = dot(lattice_[0], cross(lattice_[1], lattice_[2]));
    std::array<double, 3> lengths, angles;
    for (int i = 0; i < 3; ++i)
    {
      lengths[i] = std::sqrt(dot(lattice_[i], lattice_[i]));
      dual_[i] = cross(lattice_[(i+1)%3], lattice_[(i+2)%3]);
      for (double& d : dual_[i]) d /= volume;
    }
    for (int i = 0; i < 3; ++i)
    {
      const int j = (i+1)%3, k = (i+2)%3;
      angles[i] = std::acos(std::clamp(dot(lattice_[j], lattice_[k])/(lengths[j]*lengths[k]), -1.0, 1.0))
                  * 180.0 / std::acos(-1.0);
    }
    PME pme;
    pme.setup(1, alpha_, order_, static_cast<int>(density*lengths[0]), static_cast<int>(density*lengths[1]),
              static_cast<int>(density*lengths[2]), 1.0, 1);
    pme.setLatticeVectors(lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2], PME::LatticeType::XAligned);
    dims_ = pme.GetFFTDimension();
    helpme::Matrix<double> positions(xyz_.data(), charges_.size(), 3), charges(charges_.data(), charges_.size(), 1);
    pme.filterAtomsAndBuildSplineCache(0, positions);
    auto real = pme.spreadParameters(0, charges);
    auto reciprocal = pme.forwardTransform(real);
    pme.convolveE(reciprocal);
    auto potential = pme.inverseTransform(reciprocal);
    grid_.assign(potential, potential + static_cast<std::size_t>(dims_[0])*dims_[1]*dims_[2]);
  }

  static bool supports(const std::vector<double>& box, double cutoff)
  {
    if (box.size() != 9 || box[0] <= 0 || box[4] <= 0 || box[8] <= 0 ||
        std::abs(box[1]) > 1.e-12 || std::abs(box[2]) > 1.e-12 || std::abs(box[5]) > 1.e-12) return false;
    const std::array<Vec,3> axes{Vec{box[0],box[1],box[2]}, Vec{box[3],box[4],box[5]}, Vec{box[6],box[7],box[8]}};
    const double volume = dot(axes[0], cross(axes[1], axes[2]));
    for (int i=0; i<3; ++i)
    {
      const Vec normal = cross(axes[(i+1)%3], axes[(i+2)%3]);
      if (!(volume / std::sqrt(dot(normal,normal)) > 2.0*cutoff)) return false;
    }
    return true;
  }

  Values sample(const Vec& pos) const
  {
    std::array<int, 3> first;
    std::array<helpme::BSpline<double>, 3> spline;
    for (int d = 0; d < 3; ++d)
    {
      // Match the fractional origin used by helPME's makeBSplines.
      double f = dot(pos, dual_[d]) - static_cast<double>(1.e-6f);
      double u = (f - std::floor(f))*dims_[d];
      first[d] = static_cast<int>(u);
      spline[d].update(first[d], u - first[d], order_, 1);
    }
    double phi = 0.0;
    Vec gradient{};
    for (int z=0; z<order_; ++z)
      for (int y=0; y<order_; ++y)
        for (int x=0; x<order_; ++x)
        {
          int ix=(first[0]+x)%dims_[0], iy=(first[1]+y)%dims_[1], iz=(first[2]+z)%dims_[2];
          double v = grid_[(static_cast<std::size_t>(iz)*dims_[1]+iy)*dims_[0]+ix];
          phi         += v*spline[0][0][x]*spline[1][0][y]*spline[2][0][z];
          gradient[0] += v*spline[0][1][x]*spline[1][0][y]*spline[2][0][z];
          gradient[1] += v*spline[0][0][x]*spline[1][1][y]*spline[2][0][z];
          gradient[2] += v*spline[0][0][x]*spline[1][0][y]*spline[2][1][z];
        }
    Values value{phi, 0, 0, 0};
    for (int i=0; i<3; ++i)
      for (int d=0; d<3; ++d) value[i+1] -= gradient[d]*dims_[d]*dual_[d][i];
    constexpr double twoOverSqrtPi = 1.1283791670955125739;
    for (std::size_t i=0; i<charges_.size(); ++i)
    {
      Vec r{pos[0]-xyz_[3*i], pos[1]-xyz_[3*i+1], pos[2]-xyz_[3*i+2]};
      Vec shifts{std::nearbyint(dot(r,dual_[0])), std::nearbyint(dot(r,dual_[1])), std::nearbyint(dot(r,dual_[2]))};
      for (int d=0; d<3; ++d)
        for (int j=0; j<3; ++j) r[j] -= shifts[d]*lattice_[d][j];
      double r2 = dot(r,r);
      if (r2 >= cutoff2_) continue;
      if (r2 == 0.0) throw std::domain_error("MBX host-field probe coincides with a framework charge");
      double distance = std::sqrt(r2), a = alpha_*distance;
      double g = std::erfc(a)/distance;
      double coefficient = charges_[i]*(g + twoOverSqrtPi*alpha_*std::exp(-a*a))/r2;
      value[0] += charges_[i]*g;
      for (int d=0; d<3; ++d) value[d+1] += coefficient*r[d];
    }
    return value;
  }

 private:
  std::array<Vec,3> lattice_, dual_;
  std::vector<double> xyz_, charges_, grid_;
  std::vector<int> dims_;
  double alpha_;
  int order_;
  double cutoff2_;
};
}
