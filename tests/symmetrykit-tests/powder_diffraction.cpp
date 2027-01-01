#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import finite_value;

import skscatteringfactors;
import skpowderdiffraction;

// The powder pattern of cells small enough that every peak can be worked out by hand: where the peaks of a cubic
// cell fall and how many reflections each gathers, which of them a centring removes, and what the profile drawn
// of a single one looks like.

namespace
{
using Atom = SKPowderDiffraction::Atom;
using Settings = SKPowderDiffraction::Settings;
using Radiation = SKPowderDiffraction::Radiation;
using Anode = SKPowderDiffraction::Anode;
using PeakShape = SKPowderDiffraction::PeakShape;

constexpr double degrees = std::numbers::pi / 180.0;

// Build a cell (columns are lattice vectors) from cell parameters (angles in degrees).
double3x3 cell(double a, double b, double c, double alpha, double beta, double gamma)
{
  double ca = std::cos(alpha * degrees);
  double cb = std::cos(beta * degrees);
  double cg = std::cos(gamma * degrees);
  double sg = std::sin(gamma * degrees);
  double vf = std::sqrt(std::max(0.0, 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg));
  return double3x3(double3(a, 0.0, 0.0), double3(b * cg, b * sg, 0.0),
                   double3(c * cb, c * (ca - cb * cg) / sg, c * vf / sg));
}

double3x3 cubic(double a) { return double3x3(double3(a, 0.0, 0.0), double3(0.0, a, 0.0), double3(0.0, 0.0, a)); }

// h^2 + k^2 + l^2 of each peak, read back off its d-spacing.
std::vector<int> squaredIndices(const SKPowderDiffraction& pattern, double a)
{
  std::vector<int> result;
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks)
  {
    result.push_back(static_cast<int>(std::lround((a * a) / (peak.dSpacing * peak.dSpacing))));
  }
  return result;
}

Settings copperTo90()
{
  Settings settings = Settings::forWavelength(Radiation::XRay, 1.5418);
  settings.twoThetaMin = 5.0;
  settings.twoThetaMax = 90.0;
  settings.twoThetaStep = 0.02;
  return settings;
}
}  // namespace

TEST(scattering_factors, xray_factor_at_zero_angle_is_the_number_of_electrons)
{
  for (std::size_t atomicNumber = 1; atomicNumber <= SKScatteringFactors::maximumAtomicNumber; ++atomicNumber)
  {
    const std::optional<double> factor = SKScatteringFactors::xray(atomicNumber, 0.0);
    ASSERT_TRUE(factor.has_value());
    EXPECT_NEAR(*factor, static_cast<double>(atomicNumber), 0.05) << "atomic number " << atomicNumber;
  }
}

TEST(scattering_factors, elements_outside_a_table_are_nothing)
{
  EXPECT_FALSE(SKScatteringFactors::xray(0, 0.0).has_value());
  EXPECT_FALSE(SKScatteringFactors::xray(SKScatteringFactors::maximumAtomicNumber + 1, 0.0).has_value());
  // Doyle and Turner have no hydrogen, and there is no scattering length for polonium
  EXPECT_FALSE(SKScatteringFactors::electron(1, 0.0).has_value());
  EXPECT_FALSE(SKScatteringFactors::neutron(84).has_value());

  EXPECT_NEAR(SKScatteringFactors::neutron(1).value(), -3.7390, 1e-12);
  EXPECT_NEAR(SKScatteringFactors::neutron(14).value(), 4.1491, 1e-12);
  EXPECT_NEAR(SKScatteringFactors::electron(6, 0.0).value(), 0.7307 + 1.1951 + 0.4563 + 0.1247, 1e-12);
}

TEST(scattering_factors, anomalous_scattering_follows_the_anode)
{
  const std::complex<double> copper = SKScatteringFactors::anomalous(14, Anode::Copper);
  EXPECT_NEAR(copper.real(), 0.244, 1e-12);
  EXPECT_NEAR(copper.imag(), 0.330, 1e-12);
  const std::complex<double> molybdenum = SKScatteringFactors::anomalous(14, Anode::Molybdenum);
  EXPECT_NEAR(molybdenum.real(), 0.072, 1e-12);
  EXPECT_NEAR(molybdenum.imag(), 0.071, 1e-12);

  EXPECT_NEAR(SKScatteringFactors::wavelengths(Anode::Copper).mean, 1.5418, 1e-12);
  EXPECT_NEAR(SKScatteringFactors::wavelengths(Anode::Copper).alpha1, 1.54056, 1e-12);
  EXPECT_NEAR(SKScatteringFactors::wavelengths(Anode::Copper).alpha2, 1.54439, 1e-12);
}

// The table of f' and f'' was read from fixed columns: an f'' of ten electrons or more ran into the column of f',
// which took its tens digit as a fourth decimal (Sm at Cu K-alpha was {-5.6961, 2.32}), and f'' came out ten or
// twenty electrons too small for 48 entries from Sn to Th.
TEST(scattering_factors, anomalous_scattering_of_ten_electrons_and_more)
{
  const std::complex<double> samarium = SKScatteringFactors::anomalous(62, Anode::Copper);
  EXPECT_NEAR(samarium.real(), -5.696, 1e-12);
  EXPECT_NEAR(samarium.imag(), 12.320, 1e-12);
  const std::complex<double> gadolinium = SKScatteringFactors::anomalous(64, Anode::Copper);
  EXPECT_NEAR(gadolinium.real(), -9.242, 1e-12);
  EXPECT_NEAR(gadolinium.imag(), 11.946, 1e-12);
  const std::complex<double> radium = SKScatteringFactors::anomalous(88, Anode::Chromium);
  EXPECT_NEAR(radium.real(), -7.614, 1e-12);
  EXPECT_NEAR(radium.imag(), 20.461, 1e-12);
  const std::complex<double> lead = SKScatteringFactors::anomalous(82, Anode::Molybdenum);
  EXPECT_NEAR(lead.real(), -4.133, 1e-12);
  EXPECT_NEAR(lead.imag(), 10.102, 1e-12);

  // f' and f'' are given to three decimals at most: a fourth is a digit that belongs to f''
  for (std::size_t atomicNumber = 1; atomicNumber <= 98; ++atomicNumber)
  {
    for (const Anode anode : {Anode::Chromium, Anode::Iron, Anode::Copper, Anode::Molybdenum, Anode::Silver})
    {
      const double real = 1000.0 * SKScatteringFactors::anomalous(atomicNumber, anode).real();
      EXPECT_NEAR(real, std::round(real), 1e-6) << "element " << atomicNumber;
    }
  }
}

// A reflection that is extinct is no part of the peak whose d-spacing it shares. In a 3x3x3 supercell only the
// indices that are all multiples of three are there: (4,1,1) is not, and stands at the d-spacing of (3,3,0), whose
// peak it gave its index, and its 24 reflections to the multiplicity.
TEST(powder_diffraction, extinct_reflections_are_no_part_of_a_peak)
{
  const double a = 4.0;
  const Settings settings = copperTo90();
  const std::vector<Atom> single{Atom{double3(0.0, 0.0, 0.0), 29}};
  const SKPowderDiffraction reference = SKPowderDiffraction::compute(cubic(a), single, settings);

  std::vector<Atom> repeated;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k) repeated.push_back(Atom{double3(i / 3.0, j / 3.0, k / 3.0), 29});
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(3.0 * a), repeated, settings);

  ASSERT_EQ(pattern.peaks.size(), reference.peaks.size());
  for (std::size_t i = 0; i < pattern.peaks.size(); ++i)
  {
    const int3 expected(3 * reference.peaks[i].hkl.x, 3 * reference.peaks[i].hkl.y, 3 * reference.peaks[i].hkl.z);
    EXPECT_EQ(pattern.peaks[i].hkl, expected) << "peak " << i;
    EXPECT_EQ(pattern.peaks[i].multiplicity, reference.peaks[i].multiplicity) << "peak " << i;
    EXPECT_NEAR(pattern.peaks[i].structureFactorSquared, 729.0 * reference.peaks[i].structureFactorSquared,
                1e-6 * 729.0 * reference.peaks[i].structureFactorSquared)
        << "peak " << i;
    EXPECT_NEAR(pattern.peaks[i].intensity, reference.peaks[i].intensity, 1e-6) << "peak " << i;
  }
}

// What is extinct is told by the rounding of its own sum and not by the strongest reflection of all angles: where the
// scattering falls off steeply, for electrons and with large displacement factors, the allowed reflections at high
// angles are weaker than 1e-12 of that one, and were taken for extinct with the others. Silicon in the cell of
// diamond: the indices are all odd, or all even with a sum that is a multiple of four.
TEST(powder_diffraction, weak_reflections_at_high_angles_are_not_taken_for_extinct)
{
  const double a = 5.0;
  const auto silicon = [](double isotropicB)
  {
    std::vector<Atom> atoms;
    for (const double3& corner : {double3(0.0, 0.0, 0.0), double3(0.0, 0.5, 0.5), double3(0.5, 0.0, 0.5),
                                  double3(0.5, 0.5, 0.0)})
    {
      atoms.push_back(Atom{corner, 14, 1.0, isotropicB});
      atoms.push_back(Atom{corner + double3(0.25, 0.25, 0.25), 14, 1.0, isotropicB});
    }
    return atoms;
  };

  struct Measurement
  {
    Radiation radiation;
    double wavelength, isotropicB, twoThetaMin, twoThetaMax;
  };
  for (const Measurement& measurement : {Measurement{Radiation::XRay, 0.7107, 15.0, 85.0, 120.0},
                                         Measurement{Radiation::XRay, 0.5609, 5.0, 125.0, 170.0},
                                         Measurement{Radiation::Electron, 0.02508, 3.0, 5.4, 7.0}})
  {
    Settings settings = Settings::forWavelength(measurement.radiation, measurement.wavelength);
    settings.twoThetaMin = measurement.twoThetaMin;
    settings.twoThetaMax = measurement.twoThetaMax;
    const SKPowderDiffraction still = SKPowderDiffraction::compute(cubic(a), silicon(0.0), settings);
    const SKPowderDiffraction moving =
        SKPowderDiffraction::compute(cubic(a), silicon(measurement.isotropicB), settings);

    // the peaks are those of atoms at rest, each weaker by its own displacement factor
    ASSERT_GT(still.peaks.size(), 10uz);
    ASSERT_EQ(moving.peaks.size(), still.peaks.size()) << measurement.wavelength;
    for (std::size_t i = 0; i < moving.peaks.size(); ++i)
    {
      const SKPowderDiffraction::Peak& peak = moving.peaks[i];
      const int3 index = peak.hkl;
      const bool odd = index.x % 2 != 0 && index.y % 2 != 0 && index.z % 2 != 0;
      const bool even = index.x % 2 == 0 && index.y % 2 == 0 && index.z % 2 == 0;
      EXPECT_TRUE(odd || (even && (index.x + index.y + index.z) % 4 == 0))
          << index.x << " " << index.y << " " << index.z;
      EXPECT_EQ(peak.hkl, still.peaks[i].hkl);
      EXPECT_EQ(peak.multiplicity, still.peaks[i].multiplicity);
      const double damping = std::exp(-0.5 * measurement.isotropicB / (peak.dSpacing * peak.dSpacing));
      EXPECT_NEAR(peak.structureFactorSquared / (damping * still.peaks[i].structureFactorSquared), 1.0, 1.0e-9);
    }
  }
}

// The table of peaks and the pattern are of the same peaks. The table left out what is weaker than 1e-12 of the
// strongest peak of the range while the pattern was drawn with it: over a range that starts at low angles the peaks at
// the high ones were missing from the table, where a range of the high angles alone had them.
TEST(powder_diffraction, the_table_lists_every_peak_that_is_drawn)
{
  const double a = 5.0;
  std::vector<Atom> atoms;
  for (const double3& corner : {double3(0.0, 0.0, 0.0), double3(0.0, 0.5, 0.5), double3(0.5, 0.0, 0.5),
                                double3(0.5, 0.5, 0.0)})
  {
    atoms.push_back(Atom{corner, 14});
    atoms.push_back(Atom{corner + double3(0.25, 0.25, 0.25), 14});
  }

  struct Scan
  {
    Radiation radiation;
    double wavelength, isotropicB, twoThetaMin, twoThetaMax;
    std::size_t peaks;
  };
  for (const Scan& scan : {Scan{Radiation::XRay, 0.7107, 15.0, 5.0, 120.0, 36},
                           Scan{Radiation::XRay, 0.5609, 5.0, 5.0, 170.0, 77},
                           Scan{Radiation::Electron, 0.02508, 3.0, 0.1, 7.0, 143}})
  {
    Settings settings = Settings::forWavelength(scan.radiation, scan.wavelength);
    settings.twoThetaMin = scan.twoThetaMin;
    settings.twoThetaMax = scan.twoThetaMax;
    settings.twoThetaStep = 0.001;
    settings.u = settings.v = settings.w = 0.0;  // (lines without a width: a peak is the one point nearest to it)
    for (Atom& atom : atoms) atom.isotropicB = scan.isotropicB;
    const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

    // the sums of squares of the indices of diamond: 8 n + 3 for odd ones, 4 times a sum of three squares with an
    // even sum for the even ones
    std::set<int> allowed;
    for (int h = 0; h <= 60; ++h)
      for (int k = 0; k <= h; ++k)
        for (int l = 0; l <= k; ++l)
        {
          const int square = h * h + k * k + l * l;
          const bool odd = h % 2 != 0 && k % 2 != 0 && l % 2 != 0;
          const bool even = h % 2 == 0 && k % 2 == 0 && l % 2 == 0 && (h + k + l) % 4 == 0;
          const double sine = 0.5 * scan.wavelength * std::sqrt(static_cast<double>(square)) / a;
          if ((!odd && !even) || square == 0 || sine >= 1.0) continue;
          const double twoTheta = 2.0 * std::asin(sine) / degrees;
          if (twoTheta >= scan.twoThetaMin && twoTheta <= scan.twoThetaMax) allowed.insert(square);
        }
    ASSERT_EQ(allowed.size(), scan.peaks);
    EXPECT_EQ(squaredIndices(pattern, a), std::vector<int>(allowed.begin(), allowed.end())) << scan.wavelength;

    for (const SKPowderDiffraction::Peak& peak : pattern.peaks)
    {
      EXPECT_GT(peak.intensity, 0.0);
      const double point = std::round((peak.twoTheta - scan.twoThetaMin) / settings.twoThetaStep);
      EXPECT_GT(pattern.intensity[static_cast<std::size_t>(point)], 0.0) << peak.twoTheta;
    }
  }
}

TEST(powder_diffraction, simple_cubic_peaks_and_multiplicities)
{
  const double a = 4.0;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  const Settings settings = copperTo90();
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

  // every sum of three squares up to 13: 7 is not one
  EXPECT_EQ(squaredIndices(pattern, a), (std::vector<int>{1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13}));

  // 300 and 221 share a d-spacing, as do 310 alone, 311 alone, 222 alone and 320 alone
  const std::vector<std::size_t> multiplicities{6, 12, 8, 6, 24, 24, 12, 30, 24, 24, 8, 24};
  const std::vector<int3> indices{int3(1, 0, 0), int3(1, 1, 0), int3(1, 1, 1), int3(2, 0, 0),
                                  int3(2, 1, 0), int3(2, 1, 1), int3(2, 2, 0), int3(3, 0, 0),
                                  int3(3, 1, 0), int3(3, 1, 1), int3(2, 2, 2), int3(3, 2, 0)};
  ASSERT_EQ(pattern.peaks.size(), multiplicities.size());
  for (std::size_t i = 0; i < pattern.peaks.size(); ++i)
  {
    const SKPowderDiffraction::Peak& peak = pattern.peaks[i];
    EXPECT_EQ(peak.multiplicity, multiplicities[i]) << "peak " << i;
    EXPECT_EQ(peak.hkl, indices[i]) << "peak " << i;
    // Bragg's law
    EXPECT_NEAR(peak.twoTheta, 2.0 * std::asin(0.5 * 1.5418 / peak.dSpacing) / degrees, 1e-10);
    // one atom at the origin: |F|^2 is its scattering factor squared
    const double factor = SKScatteringFactors::xray(29, 0.25 / (peak.dSpacing * peak.dSpacing)).value();
    EXPECT_NEAR(peak.structureFactorSquared, factor * factor, 1e-9 * factor * factor);
  }

  double strongest = 0.0;
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks) strongest = std::max(strongest, peak.intensity);
  EXPECT_NEAR(strongest, 100.0, 1e-10);
  EXPECT_NEAR(std::ranges::max(pattern.intensity), 100.0, 1e-10);
  EXPECT_EQ(pattern.twoTheta.size(), pattern.intensity.size());
  EXPECT_EQ(pattern.twoTheta.size(), 4251uz);
  EXPECT_NEAR(pattern.twoTheta.front(), 5.0, 1e-12);
  EXPECT_NEAR(pattern.twoTheta.back(), 90.0, 1e-9);
}

TEST(powder_diffraction, centring_removes_reflections)
{
  const double a = 4.0;
  const Settings settings = copperTo90();

  // body-centred: h + k + l even
  const std::vector<Atom> body{Atom{double3(0.0, 0.0, 0.0), 26}, Atom{double3(0.5, 0.5, 0.5), 26}};
  EXPECT_EQ(squaredIndices(SKPowderDiffraction::compute(cubic(a), body, settings), a),
            (std::vector<int>{2, 4, 6, 8, 10, 12}));

  // face-centred: h, k and l all even or all odd
  const std::vector<Atom> face{Atom{double3(0.0, 0.0, 0.0), 29}, Atom{double3(0.5, 0.5, 0.0), 29},
                               Atom{double3(0.5, 0.0, 0.5), 29}, Atom{double3(0.0, 0.5, 0.5), 29}};
  EXPECT_EQ(squaredIndices(SKPowderDiffraction::compute(cubic(a), face, settings), a),
            (std::vector<int>{3, 4, 8, 11, 12}));
}

TEST(powder_diffraction, two_elements_scatter_with_their_difference)
{
  // caesium chloride: the reflections a body centring would remove are left with the difference of the two
  const double a = 4.123;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 55}, Atom{double3(0.5, 0.5, 0.5), 17}};
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, copperTo90());

  ASSERT_GE(pattern.peaks.size(), 2uz);
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks)
  {
    const double sSquared = 0.25 / (peak.dSpacing * peak.dSpacing);
    const double caesium = SKScatteringFactors::xray(55, sSquared).value();
    const double chlorine = SKScatteringFactors::xray(17, sSquared).value();
    const int sum = peak.hkl.x + peak.hkl.y + peak.hkl.z;
    // 300 and 221 are both odd, so the peak they share is one or the other throughout
    const double expected = (sum % 2 == 0) ? (caesium + chlorine) : (caesium - chlorine);
    EXPECT_NEAR(peak.structureFactorSquared, expected * expected, 1e-9 * expected * expected);
  }
}

TEST(powder_diffraction, temperature_factor_and_occupancy_scale_the_structure_factor)
{
  const double a = 4.0;
  const double B = 1.7;
  const std::vector<Atom> plain{Atom{double3(0.0, 0.0, 0.0), 29}};
  const std::vector<Atom> damped{Atom{double3(0.0, 0.0, 0.0), 29, 0.5, B}};
  const SKPowderDiffraction reference = SKPowderDiffraction::compute(cubic(a), plain, copperTo90());
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), damped, copperTo90());

  ASSERT_EQ(pattern.peaks.size(), reference.peaks.size());
  for (std::size_t i = 0; i < pattern.peaks.size(); ++i)
  {
    const double sSquared = 0.25 / (pattern.peaks[i].dSpacing * pattern.peaks[i].dSpacing);
    const double expected = 0.25 * std::exp(-2.0 * B * sSquared) * reference.peaks[i].structureFactorSquared;
    EXPECT_NEAR(pattern.peaks[i].structureFactorSquared, expected, 1e-9 * expected);
  }
}

TEST(powder_diffraction, oblique_cell_has_every_reflection_in_range)
{
  // the index range of an oblique cell is wider than one over its reciprocal lengths
  const double3x3 unitCell = cell(5.0, 6.0, 7.0, 70.0, 80.0, 65.0);
  const double3x3 inverseCell = unitCell.inverse();
  const std::vector<Atom> atoms{Atom{double3(0.1, 0.2, 0.3), 14}};
  Settings settings = Settings::forWavelength(Radiation::XRay, 1.5418);
  settings.twoThetaMin = 1.0;
  settings.twoThetaMax = 70.0;
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(unitCell, atoms, settings);

  std::size_t expected = 0;
  for (int h = -20; h <= 20; ++h)
    for (int k = -20; k <= 20; ++k)
      for (int l = -20; l <= 20; ++l)
      {
        if (h == 0 && k == 0 && l == 0) continue;
        const double reciprocalLength = transposedMultiply(inverseCell, double3(h, k, l)).length();
        const double sinTheta = 0.5 * 1.5418 * reciprocalLength;
        if (sinTheta >= 1.0) continue;
        const double twoTheta = 2.0 * std::asin(sinTheta) / degrees;
        if (twoTheta >= 1.0 && twoTheta <= 70.0) ++expected;
      }

  std::size_t found = 0;
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks) found += peak.multiplicity;
  EXPECT_EQ(found, expected);
  // a triclinic cell has no reflections that coincide but a reflection and its Friedel mate
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks) EXPECT_EQ(peak.multiplicity, 2uz);
}

TEST(powder_diffraction, pattern_does_not_depend_on_the_origin_or_on_the_choice_of_cell)
{
  const double3x3 unitCell = cell(5.0, 6.0, 7.0, 90.0, 105.0, 90.0);
  const std::vector<Atom> atoms{Atom{double3(0.10, 0.20, 0.30), 14}, Atom{double3(0.55, 0.15, 0.80), 8},
                                Atom{double3(0.35, 0.70, 0.45), 30}};
  const Settings settings = Settings::forAnode(Anode::Copper);
  const SKPowderDiffraction reference = SKPowderDiffraction::compute(unitCell, atoms, settings);

  std::vector<Atom> shifted = atoms;
  for (Atom& atom : shifted) atom.fractionalPosition = atom.fractionalPosition + double3(0.13, 0.27, 0.41);
  const SKPowderDiffraction moved = SKPowderDiffraction::compute(unitCell, shifted, settings);

  // the same crystal described by a cell twice as long along a
  const double3x3 doubled(double3(2.0 * unitCell.ax, 2.0 * unitCell.ay, 2.0 * unitCell.az),
                          double3(unitCell.bx, unitCell.by, unitCell.bz),
                          double3(unitCell.cx, unitCell.cy, unitCell.cz));
  std::vector<Atom> repeated;
  for (const Atom& atom : atoms)
  {
    for (double offset : {0.0, 0.5})
    {
      Atom copy = atom;
      copy.fractionalPosition.x = 0.5 * atom.fractionalPosition.x + offset;
      repeated.push_back(copy);
    }
  }
  const SKPowderDiffraction supercell = SKPowderDiffraction::compute(doubled, repeated, settings);

  ASSERT_EQ(moved.peaks.size(), reference.peaks.size());
  ASSERT_EQ(supercell.peaks.size(), reference.peaks.size());
  for (std::size_t i = 0; i < reference.peaks.size(); ++i)
  {
    EXPECT_NEAR(moved.peaks[i].twoTheta, reference.peaks[i].twoTheta, 1e-9);
    EXPECT_NEAR(moved.peaks[i].intensity, reference.peaks[i].intensity, 1e-8);
    EXPECT_NEAR(supercell.peaks[i].twoTheta, reference.peaks[i].twoTheta, 1e-9);
    EXPECT_NEAR(supercell.peaks[i].intensity, reference.peaks[i].intensity, 1e-8);
  }
  ASSERT_EQ(supercell.intensity.size(), reference.intensity.size());
  for (std::size_t i = 0; i < reference.intensity.size(); ++i)
  {
    EXPECT_NEAR(moved.intensity[i], reference.intensity[i], 1e-8);
    EXPECT_NEAR(supercell.intensity[i], reference.intensity[i], 1e-8);
  }
}

TEST(powder_diffraction, profile_of_a_single_peak)
{
  // a cubic cell whose 100 reflection falls on 22 degrees exactly, and nothing else within a degree of the range
  const double wavelength = 1.5418;
  const double a = wavelength / (2.0 * std::sin(11.0 * degrees));
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  const double fullWidth = 0.2;

  Settings settings = Settings::forWavelength(Radiation::XRay, wavelength);
  settings.twoThetaMin = 20.0;
  settings.twoThetaMax = 24.0;
  settings.twoThetaStep = 0.001;
  settings.u = 0.0;
  settings.v = 0.0;
  settings.w = fullWidth * fullWidth;
  settings.mixing = 0.3;

  const std::size_t centre = 2000;
  const std::size_t halfWidth = 100;  // half the full width, in steps
  const double gaussianHeight = std::sqrt(4.0 * std::numbers::ln2 / std::numbers::pi);
  const double lorentzianHeight = 2.0 / std::numbers::pi;

  // the height one full width from the centre, over the height at the centre
  const std::map<PeakShape, double> expected{
      {PeakShape::Gaussian, 1.0 / 16.0},
      {PeakShape::Lorentzian, 1.0 / 5.0},
      {PeakShape::PseudoVoigt, (0.3 * lorentzianHeight / 5.0 + 0.7 * gaussianHeight / 16.0) /
                                   (0.3 * lorentzianHeight + 0.7 * gaussianHeight)}};

  for (const auto& [shape, ratio] : expected)
  {
    settings.peakShape = shape;
    const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

    ASSERT_EQ(pattern.peaks.size(), 1uz);
    EXPECT_NEAR(pattern.peaks[0].twoTheta, 22.0, 1e-9);
    ASSERT_EQ(pattern.intensity.size(), 4001uz);
    EXPECT_NEAR(pattern.intensity[centre], 100.0, 1e-9);
    EXPECT_NEAR(pattern.intensity[centre - halfWidth], 50.0, 1e-6);
    EXPECT_NEAR(pattern.intensity[centre + halfWidth], 50.0, 1e-6);
    EXPECT_NEAR(pattern.intensity[centre + 2 * halfWidth], 100.0 * ratio, 1e-6);
  }
}

TEST(powder_diffraction, peak_is_drawn_at_its_own_angle)
{
  // the peak falls between two points of a coarse grid; the centre of what is drawn is the peak and not a point
  const double wavelength = 1.5418;
  const double a = wavelength / (2.0 * std::sin(0.5 * 22.013 * degrees));
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};

  Settings settings = Settings::forWavelength(Radiation::XRay, wavelength);
  settings.twoThetaMin = 20.0;
  settings.twoThetaMax = 24.0;
  settings.twoThetaStep = 0.05;
  settings.peakShape = PeakShape::Gaussian;
  settings.u = 0.0;
  settings.v = 0.0;
  settings.w = 0.04;
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

  double sum = 0.0;
  double moment = 0.0;
  for (std::size_t i = 0; i < pattern.intensity.size(); ++i)
  {
    sum += pattern.intensity[i];
    moment += pattern.intensity[i] * pattern.twoTheta[i];
  }
  EXPECT_NEAR(moment / sum, 22.013, 1e-6);
}

TEST(powder_diffraction, doublet_draws_both_lines_two_to_one)
{
  const double a = 4.0;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  const SKPowderDiffraction single = SKPowderDiffraction::compute(cubic(a), atoms, Settings::forAnode(Anode::Copper));
  const SKPowderDiffraction doublet =
      SKPowderDiffraction::compute(cubic(a), atoms, Settings::forAnode(Anode::Copper, true));

  ASSERT_EQ(doublet.peaks.size(), 2 * single.peaks.size());
  for (std::size_t i = 0; i < single.peaks.size(); ++i)
  {
    const SKPowderDiffraction::Peak& first = doublet.peaks[2 * i];
    const SKPowderDiffraction::Peak& second = doublet.peaks[2 * i + 1];
    EXPECT_NEAR(first.wavelength, 1.54056, 1e-12);
    EXPECT_NEAR(second.wavelength, 1.54439, 1e-12);
    EXPECT_NEAR(first.dSpacing, second.dSpacing, 1e-12);
    EXPECT_NEAR(first.twoTheta, 2.0 * std::asin(0.5 * 1.54056 / first.dSpacing) / degrees, 1e-10);
    EXPECT_NEAR(second.twoTheta, 2.0 * std::asin(0.5 * 1.54439 / second.dSpacing) / degrees, 1e-10);
    EXPECT_NEAR((first.intensity / first.lorentzPolarization) / (second.intensity / second.lorentzPolarization), 2.0,
                1e-9);
  }
}

TEST(powder_diffraction, neutrons_see_the_scattering_lengths)
{
  // a hydride: hydrogen scatters neutrons in antiphase, and hardly scatters X-rays at all
  const double a = 4.0;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 3}, Atom{double3(0.5, 0.5, 0.5), 1}};
  Settings settings = Settings::forWavelength(Radiation::Neutron, 1.5418);
  settings.twoThetaMin = 5.0;
  settings.twoThetaMax = 60.0;
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

  const double lithium = SKScatteringFactors::neutron(3).value();
  const double hydrogen = SKScatteringFactors::neutron(1).value();
  ASSERT_FALSE(pattern.peaks.empty());
  for (const SKPowderDiffraction::Peak& peak : pattern.peaks)
  {
    const int sum = peak.hkl.x + peak.hkl.y + peak.hkl.z;
    const double expected = (sum % 2 == 0) ? (lithium + hydrogen) : (lithium - hydrogen);
    EXPECT_NEAR(peak.structureFactorSquared, expected * expected, 1e-9 * expected * expected);
    const double theta = 0.5 * peak.twoTheta * degrees;
    EXPECT_NEAR(peak.lorentzPolarization, 1.0 / (std::sin(2.0 * theta) * std::sin(theta)), 1e-9);
  }
}

TEST(powder_diffraction, what_cannot_be_measured_is_refused)
{
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 1}};

  // no electron scattering factor for hydrogen
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, Settings::forWavelength(Radiation::Electron, 0.025)),
               std::invalid_argument);
  // not an element
  const std::vector<Atom> unknown{Atom{double3(0.0, 0.0, 0.0), 0}};
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), unknown), std::invalid_argument);

  Settings settings;
  settings.twoThetaMax = 180.0;
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, settings), std::invalid_argument);
  settings = Settings{};
  settings.twoThetaStep = 0.0;
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, settings), std::invalid_argument);
  settings = Settings{};
  settings.lines.clear();
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, settings), std::invalid_argument);
  settings = Settings{};
  settings.lines = {SKPowderDiffraction::Line{0.0, 1.0}};
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, settings), std::invalid_argument);

  EXPECT_THROW(SKPowderDiffraction::compute(double3x3(double3(1.0, 0.0, 0.0), double3(2.0, 0.0, 0.0),
                                                      double3(0.0, 0.0, 1.0)),
                                            atoms),
               std::invalid_argument);

  // an empty cell scatters nothing, and that is a pattern
  const SKPowderDiffraction empty = SKPowderDiffraction::compute(cubic(4.0), std::span<const Atom>{});
  EXPECT_TRUE(empty.peaks.empty());
  EXPECT_EQ(empty.intensity.size(), 4701uz);
  EXPECT_EQ(std::ranges::max(empty.intensity), 0.0);
}

// Input that cannot be worked out is refused: a line of infinite weight made every intensity not a number, and a
// wavelength of 1e-12 Angstrom overflowed the count of the Miller indices.
TEST(powder_diffraction, input_that_is_not_finite_or_out_of_reach_is_refused)
{
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};

  Settings infiniteWeight = copperTo90();
  // the infinity from its bits: this file is compiled with finite mathematics only as well, under which the
  // constant is whatever the optimiser makes of it (it arrived as 1.0)
  const std::uint64_t infinityBits = 0x7ff0000000000000ull;
  infiniteWeight.lines = {SKPowderDiffraction::Line{1.54, 1.0}};
  std::memcpy(&infiniteWeight.lines[0].weight, &infinityBits, sizeof(double));
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, infiniteWeight), std::invalid_argument);

  Settings shortWavelength = copperTo90();
  shortWavelength.lines = {SKPowderDiffraction::Line{1.0e-12, 1.0}};
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, shortWavelength), std::invalid_argument);

  Settings tinyStep = copperTo90();
  tinyStep.twoThetaStep = 1.0e-12;
  EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, tinyStep), std::invalid_argument);
}

// A peak of no width just outside the range is not drawn onto its first or last point: the pattern has a line
// only where the table has a peak.
TEST(powder_diffraction, a_line_outside_the_range_is_not_drawn_onto_its_edge)
{
  const double a = 4.0;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  Settings settings = copperTo90();
  settings.u = 0.0;
  settings.v = 0.0;
  settings.w = 0.0;
  settings.twoThetaStep = 0.5;
  const SKPowderDiffraction whole = SKPowderDiffraction::compute(cubic(a), atoms, settings);
  ASSERT_FALSE(whole.peaks.empty());

  // a range that starts 0.2 degrees, less than half a step, past the first peak
  settings.twoThetaMin = whole.peaks.front().twoTheta + 0.2;
  const SKPowderDiffraction clipped = SKPowderDiffraction::compute(cubic(a), atoms, settings);
  ASSERT_FALSE(clipped.peaks.empty());
  EXPECT_GT(clipped.peaks.front().twoTheta, settings.twoThetaMin);
  EXPECT_DOUBLE_EQ(clipped.intensity.front(), 0.0);
}

namespace
{
// a value from its bits, read back through a volatile copy: this file is compiled with finite mathematics only,
// under which a NaN or an infinity that the compiler sees as a constant is whatever the optimiser makes of it
double fromBits(std::uint64_t bits)
{
  volatile std::uint64_t stored = bits;
  const std::uint64_t copy = stored;
  return std::bit_cast<double>(copy);
}
}  // namespace

// An atom whose position, occupancy or temperature factor is not a finite number is refused. An infinite temperature
// factor took the atom out of the crystal (exp(-B s^2) = 0) and the pattern of the others came back; a position that
// is not a number was noticed only when a reflection fell in the range.
TEST(powder_diffraction, an_atom_that_is_not_finite_is_refused)
{
  const double notANumber = fromBits(0x7FF8000000000000ull);
  const double infinity = fromBits(0x7FF0000000000000ull);
  const Settings settings = copperTo90();
  // a range below the first reflection of the cell: no reflection is worked out
  Settings noReflection = copperTo90();
  noReflection.twoThetaMin = 3.0;
  noReflection.twoThetaMax = 10.0;

  for (const double value : {notANumber, infinity, -infinity})
  {
    for (int field = 0; field < 5; ++field)
    {
      std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}, Atom{double3(0.5, 0.5, 0.5), 17, 1.0, 0.5}};
      if (field == 0) atoms[1].fractionalPosition.x = value;
      if (field == 1) atoms[1].fractionalPosition.y = value;
      if (field == 2) atoms[1].fractionalPosition.z = value;
      if (field == 3) atoms[1].occupancy = value;
      if (field == 4) atoms[1].isotropicB = value;
      EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, settings), std::invalid_argument)
          << "field " << field << " = " << value;
      EXPECT_THROW(SKPowderDiffraction::compute(cubic(4.0), atoms, noReflection), std::invalid_argument)
          << "field " << field << " = " << value << ", no reflection in range";
    }
  }
}

// Peaks of finite intensity whose pattern overflows: a line is drawn with its intensity over the step, a profile with
// its intensity over its width. The scaling to 100 then made the infinite points not a number and all others zero,
// and that came back as the pattern.
TEST(powder_diffraction, a_pattern_that_overflows_is_refused)
{
  // a cubic cell whose 100 reflection falls on 22 degrees, a point of the grid, and nothing else near the range
  const double wavelength = 1.5418;
  const double a = wavelength / (2.0 * std::sin(11.0 * degrees));
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  Settings settings = Settings::forWavelength(Radiation::XRay, wavelength);
  settings.twoThetaMin = 20.0;
  settings.twoThetaMax = 24.0;
  settings.twoThetaStep = 0.001;

  // the peak before any scaling, for a line of weight one
  const SKPowderDiffraction reference = SKPowderDiffraction::compute(cubic(a), atoms, settings);
  ASSERT_EQ(reference.peaks.size(), 1uz);
  const double strongest = reference.peaks[0].lorentzPolarization * reference.peaks[0].structureFactorSquared *
                           static_cast<double>(reference.peaks[0].multiplicity);
  ASSERT_GT(strongest, 0.0);

  // a weight that leaves the peak finite, at 1e306: as a line over a step of 0.001, or as a profile of width 0.001
  // (a height of 788 per degree at its centre), it is past the largest number
  settings.lines = {SKPowderDiffraction::Line{wavelength, 1.0e306 / strongest}};
  for (const double width : {0.0, 1.0e-3})
  {
    settings.u = 0.0;
    settings.v = 0.0;
    settings.w = width * width;
    EXPECT_THROW(SKPowderDiffraction::compute(cubic(a), atoms, settings), std::invalid_argument) << "width " << width;
  }

  // the same crystal a factor of 1e10 below that is a pattern like any other
  settings.lines = {SKPowderDiffraction::Line{wavelength, 1.0e296 / strongest}};
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);
  ASSERT_EQ(pattern.peaks.size(), 1uz);
  EXPECT_NEAR(pattern.peaks[0].intensity, 100.0, 1e-9);
  EXPECT_NEAR(std::ranges::max(pattern.intensity), 100.0, 1e-9);
  EXPECT_NEAR(pattern.intensity[2000], 100.0, 1e-9);
}

// A peak of no width is drawn into the point of the grid nearest to it, also when that is the last point and the
// peak lies beyond it: from 3 to 50 degrees in steps of 0.3 the last point is 49.8, and a line at 49.98, in the
// range and in the table of peaks, rounded to a point past the end and was left out of the pattern.
TEST(powder_diffraction, a_line_between_the_last_point_and_the_end_of_the_range_is_drawn)
{
  const double wavelength = 1.5418;
  const double a = wavelength / (2.0 * std::sin(0.5 * 49.98 * degrees));
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};

  Settings settings = Settings::forWavelength(Radiation::XRay, wavelength);
  settings.twoThetaMin = 3.0;
  settings.twoThetaMax = 50.0;
  settings.twoThetaStep = 0.3;
  settings.u = 0.0;
  settings.v = 0.0;
  settings.w = 0.0;
  const SKPowderDiffraction pattern = SKPowderDiffraction::compute(cubic(a), atoms, settings);

  ASSERT_EQ(pattern.peaks.size(), 1uz);
  EXPECT_NEAR(pattern.peaks[0].twoTheta, 49.98, 1e-9);
  ASSERT_EQ(pattern.intensity.size(), 157uz);
  EXPECT_NEAR(pattern.twoTheta.back(), 49.8, 1e-9);
  EXPECT_NEAR(pattern.intensity.back(), 100.0, 1e-9);
  EXPECT_NEAR(std::accumulate(pattern.intensity.begin(), pattern.intensity.end(), 0.0), 100.0, 1e-9);

  // and at the start: a line that the table takes, a hair below the range, on a grid finer than that hair
  const double first = 22.0 - 0.9e-9;
  const double b = wavelength / (2.0 * std::sin(0.5 * first * degrees));
  settings.twoThetaMin = 22.0;
  settings.twoThetaMax = 22.0 + 1.0e-7;
  settings.twoThetaStep = 1.0e-9;
  const SKPowderDiffraction fine = SKPowderDiffraction::compute(cubic(b), atoms, settings);
  ASSERT_EQ(fine.peaks.size(), 1uz);
  EXPECT_LT(fine.peaks[0].twoTheta, 22.0 - 0.5e-9);
  EXPECT_NEAR(fine.intensity.front(), 100.0, 1e-9);
}

// The table and the pattern are scaled to their strongest value, whatever that is. The factor 100 / strongest is beyond
// the range of a double for a strongest value below 6e-307: the strongest peak came out as an infinity, and the points
// of the pattern without intensity as not numbers.
TEST(powder_diffraction, a_pattern_of_the_smallest_intensities_is_the_pattern)
{
  const double wavelength = 1.5418;
  const std::vector<Atom> atoms{Atom{double3(0.0, 0.0, 0.0), 29}};
  Settings settings = Settings::forWavelength(Radiation::XRay, wavelength);
  settings.twoThetaMin = 20.0;
  settings.twoThetaMax = 60.0;
  settings.twoThetaStep = 0.05;
  settings.lines = {SKPowderDiffraction::Line{wavelength, 1.0}};

  for (const double width : {0.0, 0.2})
  {
    settings.u = 0.0;
    settings.v = 0.0;
    settings.w = width * width;
    settings.lines[0].weight = 1.0;
    const SKPowderDiffraction reference = SKPowderDiffraction::compute(cubic(4.0), atoms, settings);
    ASSERT_GT(reference.peaks.size(), 2uz);
    const double strongest = std::ranges::max(reference.peaks, {}, &SKPowderDiffraction::Peak::intensity).intensity;
    ASSERT_NEAR(strongest, 100.0, 1.0e-9);

    // the strongest peak before it is scaled: 100 of the table in units of the intensity of a peak
    const SKPowderDiffraction::Peak& first = reference.peaks[0];
    const double unscaled = first.lorentzPolarization * first.structureFactorSquared *
                            static_cast<double>(first.multiplicity) * 100.0 / first.intensity;
    settings.lines[0].weight = 1.0e-307 / unscaled;
    ASSERT_GT(settings.lines[0].weight, 0.0);
    const SKPowderDiffraction small = SKPowderDiffraction::compute(cubic(4.0), atoms, settings);

    ASSERT_EQ(small.peaks.size(), reference.peaks.size()) << "width " << width;
    for (std::size_t i = 0; i < small.peaks.size(); ++i)
    {
      ASSERT_TRUE(isFiniteValue(small.peaks[i].intensity)) << "width " << width << " peak " << i;
      EXPECT_NEAR(small.peaks[i].intensity, reference.peaks[i].intensity, 1.0e-6) << "width " << width << " peak " << i;
    }
    ASSERT_EQ(small.intensity.size(), reference.intensity.size());
    for (std::size_t i = 0; i < small.intensity.size(); ++i)
    {
      ASSERT_TRUE(isFiniteValue(small.intensity[i])) << "width " << width << " point " << i;
      ASSERT_NEAR(small.intensity[i], reference.intensity[i], 1.0e-6) << "width " << width << " point " << i;
    }
  }
}
