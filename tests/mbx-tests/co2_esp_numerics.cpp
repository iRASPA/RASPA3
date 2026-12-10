// Host-side checks of the functions shared with the CUDA ESP electrostatics kernels.
#include <cmath>
#include <stdexcept>

#ifndef __CUDACC__
#define __host__
#define __device__
#endif
#include "../../src/raspakit/mbx/gpu-pme/full-electrostatics/co2_esp.cuh"

namespace
{
void near(double value, double expected, double tolerance)
{
  if (!std::isfinite(value) || std::abs(value - expected) > tolerance)
    throw std::runtime_error("ESP polynomial, radial derivative, or mesh symmetry regression");
}

// Composite Simpson integration of the finite Fourier transform of an even prolate.
double cosineTransform(double (*shape)(double), double frequency)
{
  constexpr int intervals = 1024;
  double sum = 0.0;
  for (int i = 0; i <= intervals; ++i)
  {
    double x = static_cast<double>(i) / intervals;
    int weight = (i == 0 || i == intervals) ? 1 : (i % 2 ? 4 : 2);
    sum += weight * shape(x * x) * std::cos(frequency * x);
  }
  return sum / (3 * intervals);
}
}  // namespace

int main()
{
  using namespace co2_esp;
  for (bool spreading : {false, true})
  {
    auto shape = spreading ? windowShape : splitShape;
    double c = spreading ? windowC : splitC;
    double zeroMode = cosineTransform(shape, 0.0);
    for (double x : {0.0, 0.1, 0.5, 0.9, 1.0}) near(cosineTransform(shape, c * x) / zeroMode, shape(x * x), 1.e-10);
  }

  constexpr double rc = 9.0, h = 1.e-4;
  for (double r : {1.5, 3.5, 6.0, 8.95})
  {
    auto center = radial(r, rc), left = radial(r - h, rc), right = radial(r + h, rc);
    double negativeDerivativeOverR = -(right.potential - left.potential) / (2 * h * r);
    near(negativeDerivativeOverR, (center.potential + center.h) / (r * r), 2.e-8);
    double secondDerivative = (right.potential - 2 * center.potential + left.potential) / (h * h);
    near(secondDerivative, 2 * negativeDerivativeOverR + center.b2extra, 5.e-8);
  }

  // In the limit r -> 0, r times the radial coefficient tends to minus the dipole damping scale.
  constexpr double closeDistance = 1.e-12, inverseWidth2 = 0.5, chargeDamping = 0.4, dipoleDamping = 0.6;
  auto contact = dampedContact(closeDistance, rc, inverseWidth2, chargeDamping, dipoleDamping);
  near(contact.potential, -chargeSelf / rc, 1.e-12);
  near(contact.field, -dipoleSelf / (rc * rc * rc), 1.e-12);
  near(contact.isotropic, -dipoleSelf / (rc * rc * rc), 1.e-12);
  near(closeDistance * contact.radial, -dipoleDamping * inverseWidth2 * inverseWidth2, 1.e-12);

  int dims[] = {meshDimension(27.0, rc), meshDimension(25.0, rc), meshDimension(22.0, rc)};
  const double inverse[] = {1.0 / 27, 8.0 / (27 * 25), 0.0, 0.0, 1.0 / 25, 0.0, 0.0, 0.0, 1.0 / 22};
  auto spectral = influence(dims, inverse, 27.0 * 25 * 22, rc);
  int xHalf = dims[0] / 2 + 1;
  auto index = [&](int y, int z) { return (y * xHalf) * dims[2] + z; };
  near(spectral[0], 0.0, 0.0);
  if (!(spectral[index(1, 2)] > 0.0)) throw std::runtime_error("ESP mode inside cutoff missing");
  near(spectral[index(1, 2)], spectral[index(dims[1] - 1, dims[2] - 2)], 1.e-14);
}
