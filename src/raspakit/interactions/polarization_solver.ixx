module;

export module interactions_polarization_solver;

import std;
import double3;
import finite_value;

export namespace Interactions::Polarization
{
// PCG for (alpha^-1 - T) mu = E. Sites with zero polarizability
// are outside the solve. The preconditioner is the direct response.
struct Solver
{
  std::vector<double3> moments, residual, direction, product;
  std::size_t iterations{};
  double relativeResidual{};

  template <typename Operator>
  void solve(Operator& op, std::span<const double3> field, double tolerance, std::size_t limit)
  {
    const auto n = field.size();
    moments.assign(n, {});
    residual.assign(field.begin(), field.end());
    direction.resize(n);
    product.resize(n);
    iterations = 0;
    relativeResidual = 0.0;
    double initial{};
    for (auto i : op.active)
    {
      direction[i] = op.alpha[i] * field[i];
      initial += double3::dot(field[i], direction[i]);
    }
    if (!isFiniteValue(initial)) throw std::runtime_error("Mutual polarization has a nonfinite permanent field");
    if (initial == 0.0) return;

    double norm = initial;
    while (iterations < limit)
    {
      op.apply(direction, product);
      double curvature{};
      for (auto i : op.active) curvature += double3::dot(direction[i], product[i]);
      if (!isFiniteValue(curvature) || !(curvature > 0.0))
        throw std::runtime_error(
            "Mutual polarization has nonpositive or nonfinite PCG curvature. "
            "Check site separations, polarizabilities and damping.");
      const double step = norm / curvature;
      double next{};
      for (auto i : op.active)
      {
        moments[i] += step * direction[i];
        residual[i] -= step * product[i];
        next += op.alpha[i] * residual[i].length_squared();
      }
      ++iterations;
      if (!isFiniteValue(next)) throw std::runtime_error("Nonfinite mutual polarization residual");
      relativeResidual = std::sqrt(next / initial);
      if (relativeResidual <= tolerance) return;
      const double beta = next / norm;
      for (auto i : op.active) direction[i] = op.alpha[i] * residual[i] + beta * direction[i];
      norm = next;
    }
    throw std::runtime_error(
        std::format("Mutual polarization PCG failed to converge in {} iterations "
                    "(relative residual {}, tolerance {})",
                    limit, relativeResidual, tolerance));
  }
};
}  // namespace Interactions::Polarization
