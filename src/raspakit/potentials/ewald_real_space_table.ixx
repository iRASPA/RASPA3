module;

export module potential_ewald_real_space_table;

import std;

/**
 * \brief Tabulated Ewald real-space Coulomb term u(r^2) = erfc(alpha r) / r.
 *
 * The table is a cubic Hermite spline on a uniform grid in r^2 (not r), so a fully coupled charged pair needs
 * neither erfc, exp, a square root, nor a division: the gradient factor dU/dr / r equals 2 dU/d(r^2), the
 * derivative of the interpolant. The interpolant is C1 and the force is the exact derivative of the interpolated
 * energy, so energy is conserved to rounding regardless of the table error.
 *
 * The node spacing is fixed ('defaultSpacing', 0.00875 Angstrom^2, i.e. 16384 intervals for a 12 Angstrom
 * cutoff): the interpolation error is below 1e-9 relative at r = 1 Angstrom and falls quickly with r (the fourth
 * derivative of u with respect to r^2 scales as r^-9). The range is [1 Angstrom^2, cutoff^2] but is capped at
 * 'defaultMaximumIntervals' nodes (4 MB, about 48 Angstrom), so an unusually large cutoff does not blow up the table
 * or degrade its resolution; pairs beyond the covered range and pairs closer than 1 Angstrom (which do not occur
 * between molecules except in overlapping Monte Carlo trial configurations) fall back to the library erfc.
 *
 * The table is owned by the ForceField (see ForceField::updateEwaldRealSpaceTable) and used by
 * Potentials::potentialCoulomb for the energy and gradient of fully coupled pairs, and by the spatial-decomposition
 * molecular-dynamics pair kernel. The same spline is also stored as the four polynomial coefficients of every
 * interval ('coefficients'), the form an energy-only SIMD kernel reads with one contiguous load per lane (the
 * Monte Carlo neighbourhood kernel).
 */
export struct EwaldRealSpaceTable
{
  static constexpr double defaultSpacing{0.00875};               ///< Node spacing in r^2 [Angstrom^2].
  static constexpr std::size_t defaultMaximumIntervals{262144};  ///< Cap on the number of intervals.

  double alpha{0.0};
  double rrMin{1.0};
  double rrMax{0.0};
  double spacing{1.0};
  double inverseSpacing{1.0};
  bool rangeCapped{false};           ///< The requested range exceeded the cap; rrMax is below the cutoff squared.
  std::vector<double> value{};       ///< u at the nodes.
  std::vector<double> derivative{};  ///< du/d(r^2) at the nodes.
  /// The Hermite cubic of interval k in t = (rr - node_k) / spacing as u = ((a t + b) t + c) t + d, stored as
  /// (a, b, c, d) at coefficients[4 k .. 4 k + 3]; one entry per node (the interval starting at it), so an index
  /// up to value.size() - 2 is valid, as with 'interpolate'.
  std::vector<double> coefficients{};
  /// Process-wide monotonic version assigned by build(); 0 means unbuilt or externally populated.
  std::uint64_t version{0};

  void build(double alphaValue, double rMaxValue, double spacingValue = defaultSpacing,
             std::size_t maximumIntervals = defaultMaximumIntervals)
  {
    alpha = alphaValue;
    rrMin = 1.0;
    spacing = spacingValue;
    inverseSpacing = 1.0 / spacing;
    const double requestedRRMax = std::max(rMaxValue * rMaxValue * 1.002, rrMin + spacing);
    std::size_t intervals = static_cast<std::size_t>(std::ceil((requestedRRMax - rrMin) * inverseSpacing));
    rangeCapped = intervals > maximumIntervals;
    if (rangeCapped) intervals = maximumIntervals;
    rrMax = rrMin + static_cast<double>(intervals) * spacing;
    value.resize(intervals + 2);
    derivative.resize(intervals + 2);
    for (std::size_t k = 0; k < intervals + 2; ++k)
    {
      const double rr = rrMin + static_cast<double>(k) * spacing;
      exact(rr, value[k], derivative[k]);
    }
    coefficients.resize(4 * (intervals + 1));
    for (std::size_t k = 0; k + 1 < intervals + 2; ++k)
    {
      const double p0 = value[k], p1 = value[k + 1];
      const double m0 = derivative[k] * spacing, m1 = derivative[k + 1] * spacing;
      coefficients[4 * k + 0] = 2.0 * p0 + m0 - 2.0 * p1 + m1;
      coefficients[4 * k + 1] = -3.0 * p0 - 2.0 * m0 + 3.0 * p1 - m1;
      coefficients[4 * k + 2] = m0;
      coefficients[4 * k + 3] = p0;
    }
    static std::atomic<std::uint64_t> nextVersion{1};
    version = nextVersion.fetch_add(1, std::memory_order_relaxed);
  }

  /// True when the interpolant covers every distance up to \p rMaxValue (no exact fallback beyond rrMin needed).
  [[nodiscard]] bool spans(double rMaxValue) const { return !value.empty() && rMaxValue * rMaxValue * 1.001 <= rrMax; }

  /// True when the table was built for \p alphaValue and needs no rebuild for the distance \p rMaxValue: it either
  /// spans it or is already at the range cap.
  [[nodiscard]] bool matches(double alphaValue, double rMaxValue) const
  {
    return !value.empty() && alpha == alphaValue && (spans(rMaxValue) || rangeCapped);
  }

  /// True when the table was built for \p alphaValue and the interpolant is valid at the squared distance \p rr.
  [[clang::always_inline]] [[nodiscard]] inline bool covers(double alphaValue, double rr) const
  {
    return alpha == alphaValue && rr >= rrMin && rr < rrMax;
  }

  /// u(r^2) and du/d(r^2) from the library functions.
  void exact(double rr, double& u, double& dudrr) const
  {
    const double r = std::sqrt(rr);
    const double inverseR = 1.0 / r;
    const double erfcTerm = std::erfc(alpha * r);
    const double gaussian = std::exp(-alpha * alpha * rr) * std::numbers::inv_sqrtpi_v<double>;
    u = erfcTerm * inverseR;
    // du/dr = -(erfc(alpha r) / r^2 + 2 alpha exp(-alpha^2 r^2) / (sqrt(pi) r)), du/d(r^2) = du/dr / (2 r)
    dudrr = -0.5 * (erfcTerm * inverseR * inverseR + 2.0 * alpha * gaussian * inverseR) * inverseR;
  }

  /// u(r^2) and du/d(r^2) by cubic Hermite interpolation; rr must satisfy rrMin <= rr < rrMax (see covers).
  [[clang::always_inline]] inline void interpolate(double rr, double& u, double& dudrr) const
  {
    const double position = (rr - rrMin) * inverseSpacing;
    const std::size_t k = static_cast<std::size_t>(position);
    const double t = position - static_cast<double>(k);
    // The Hermite cubic of the interval in Horner form from its stored coefficients (a, b, c, d): one contiguous
    // load, instead of the node values and derivatives of two arrays and the evaluation of the four basis
    // polynomials. The node arrays stay the exact data the coefficients were built from.
    const double* c = &coefficients[4 * k];
    u = ((c[0] * t + c[1]) * t + c[2]) * t + c[3];
    // du/d(r^2) = (du/dt) / spacing
    dudrr = ((3.0 * c[0] * t + 2.0 * c[1]) * t + c[2]) * inverseSpacing;
  }

  /// u(r^2) and du/d(r^2) by cubic Hermite interpolation (exact fallback below rrMin; rr must be below rrMax).
  [[clang::always_inline]] inline void evaluate(double rr, double& u, double& dudrr) const
  {
    if (rr < rrMin) [[unlikely]]
    {
      exact(rr, u, dudrr);
      return;
    }
    interpolate(rr, u, dudrr);
  }
};
