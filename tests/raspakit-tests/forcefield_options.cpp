#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import double3;
import forcefield;
import simulationbox;

#define ORIENTATION_KERNEL_IMPORT_STD
#include "../../src/raspakit/mbx/orientation_kernel.hpp"
#undef ORIENTATION_KERNEL_IMPORT_STD

// Force-field JSON options for the CBMC internal samplers (ring-closure Monte-Carlo tuning knobs).

namespace
{
std::string forceFieldJson(std::string_view extraOptions)
{
  return std::format(R"({{
  "PseudoAtoms": [
    {{
      "name": "CH4", "framework": false, "print_to_output": true,
      "element": "C", "print_as": "C", "mass": 16.04246, "charge": 0.0
    }}
  ],
  "SelfInteractions": [
    {{
      "name": "CH4", "type": "lennard-jones", "parameters": [158.5, 3.72]
    }}
  ],
  "MixingRule": "Lorentz-Berthelot",
  "TruncationMethod": "shifted",
  "TailCorrections": false,
  "CutOffVDW": 11.8{}{}
}})",
                     extraOptions.empty() ? "" : ",\n  ", extraOptions);
}

std::optional<ForceField> parse(std::string_view extraOptions)
{
  TemporaryDirectory dir;
  dir.write("force_field.json", forceFieldJson(extraOptions));
  return ForceField::readForceField(dir.path().string(), "force_field.json");
}
}  // namespace

TEST(forcefield_options, ring_mc_knobs_have_defaults)
{
  std::optional<ForceField> forceField = parse("");
  ASSERT_TRUE(forceField.has_value());
  EXPECT_EQ(forceField->settings.numberOfTrialMovesPerOpenBead, 150uz);
  EXPECT_DOUBLE_EQ(forceField->settings.cbmcRingCrankshaftProbability, 0.2);
  EXPECT_DOUBLE_EQ(forceField->settings.cbmcRingTiltProbability, 0.25);
}

TEST(forcefield_options, ring_mc_knobs_are_parsed)
{
  std::optional<ForceField> forceField = parse(
      R"("NumberOfTrialMovesPerOpenBead": 60,
  "CBMCRingCrankshaftProbability": 0.35,
  "CBMCRingTiltProbability": 0.1)");
  ASSERT_TRUE(forceField.has_value());
  EXPECT_EQ(forceField->settings.numberOfTrialMovesPerOpenBead, 60uz);
  EXPECT_DOUBLE_EQ(forceField->settings.cbmcRingCrankshaftProbability, 0.35);
  EXPECT_DOUBLE_EQ(forceField->settings.cbmcRingTiltProbability, 0.1);
}

TEST(forcefield_options, ring_mc_probabilities_outside_unit_interval_throw)
{
  EXPECT_THROW(parse(R"("CBMCRingCrankshaftProbability": 1.5)"), std::runtime_error);
  EXPECT_THROW(parse(R"("CBMCRingTiltProbability": -0.1)"), std::runtime_error);
}

// operator== must compare the pseudo-atoms of the two force fields (it used to compare iterators into the
// same container, so force fields differing only in their pseudo-atoms compared equal).
TEST(forcefield_options, equality_compares_the_pseudo_atoms)
{
  const ForceField a({{"CH4", false, 16.04, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                     ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  ForceField b = a;
  EXPECT_TRUE(a == b);

  b.pseudoAtoms[0].mass = 15.0;
  EXPECT_FALSE(a == b);

  ForceField c = a;
  c.pseudoAtoms[0].name = "CH3";
  EXPECT_FALSE(a == c);
}

// "CutOff": "auto" sets the cut-off to half the box at run time; the potential shifts and the tail corrections
// (and the switching constants) must follow it instead of staying at the value of the force-field file.
TEST(forcefield_options, automatic_cutoff_recomputes_shifts_and_tail_corrections)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  // the next double below half the width: 10.0 less the machine epsilon is 10.0 again (the spacing of the doubles
  // there is eight times larger), and a pair at exactly half a width was in or out by its rounding
  const double automaticCutOff = std::nextafter(10.0, 0.0);
  ASSERT_LT(automaticCutOff, 10.0);

  ForceField automatic({{"CH4", false, 16.04, 0.0, 0.0, 6, false}, {"O", true, 16.0, 0.0, 0.0, 8, false}},
                       {{158.5, 3.72}, {53.0, 3.3}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                       true, true, false);
  automatic.cutOffFrameworkVDWAutomatic = true;
  automatic.cutOffMoleculeVDWAutomatic = true;
  const double shiftAt12 = automatic.data[0].shift;
  const double tailAt12 = automatic.data[0].tailCorrectionEnergy;

  automatic.initializeAutomaticCutOff(box);
  EXPECT_EQ(automatic.cutOffMoleculeVDW, automaticCutOff);
  EXPECT_EQ(automatic.cutOffFrameworkVDW, automaticCutOff);
  EXPECT_LT(automatic.cutOffMoleculeVDW, 0.5 * box.perpendicularWidths().x);

  const ForceField reference({{"CH4", false, 16.04, 0.0, 0.0, 6, false}, {"O", true, 16.0, 0.0, 0.0, 8, false}},
                             {{158.5, 3.72}, {53.0, 3.3}}, ForceField::MixingRule::Lorentz_Berthelot,
                             automaticCutOff, automaticCutOff, 12.0, true, true, false);
  for (std::size_t pair = 0; pair < 4; ++pair)
  {
    EXPECT_DOUBLE_EQ(automatic.data[pair].shift, reference.data[pair].shift);
    EXPECT_DOUBLE_EQ(automatic.data[pair].tailCorrectionEnergy, reference.data[pair].tailCorrectionEnergy);
    EXPECT_DOUBLE_EQ(automatic.data[pair].tailCorrectionPressure, reference.data[pair].tailCorrectionPressure);
  }
  EXPECT_NE(automatic.data[0].shift, shiftAt12);
  EXPECT_NE(automatic.data[0].tailCorrectionEnergy, tailAt12);

  // explicit cut-offs are left alone
  ForceField explicitCutOff = reference;
  explicitCutOff.initializeAutomaticCutOff(SimulationBox(30.0, 30.0, 30.0));
  EXPECT_DOUBLE_EQ(explicitCutOff.cutOffMoleculeVDW, automaticCutOff);
  EXPECT_DOUBLE_EQ(explicitCutOff.data[0].shift, reference.data[0].shift);
}

// Switching a shifted force field to plain truncation has to drop the shifts it computed before.
TEST(forcefield_options, truncating_a_shifted_force_field_clears_the_shifts)
{
  std::optional<ForceField> forceField = parse("");
  ASSERT_TRUE(forceField.has_value());
  ASSERT_NE(forceField->data[0].shift, 0.0);

  forceField->setTruncationMethod(ForceField::TruncationMethod::Truncated);
  EXPECT_DOUBLE_EQ(forceField->data[0].shift, 0.0);
}

// An integer JSON number is a valid value for a floating-point option.
TEST(forcefield_options, integer_valued_floating_point_options_are_read)
{
  std::optional<ForceField> forceField = parse(R"("EwaldPrecision": 1)");
  ASSERT_TRUE(forceField.has_value());
  EXPECT_DOUBLE_EQ(forceField->EwaldPrecision, 1.0);
}

// The self interactions can be given with the pseudo-atoms instead of in a table of their own.
TEST(forcefield_options, self_interactions_of_the_pseudo_atoms_equal_those_of_the_table)
{
  const auto read = [](std::string_view oxygen, std::string_view carbon, std::string_view table)
  {
    TemporaryDirectory dir;
    dir.write("force_field.json", std::format(R"({{
  "PseudoAtoms": [
    {{"name": "O", "element": "O", "print_as": "O", "mass": 15.9994, "charge": 0.0{}}},
    {{"name": "C", "element": "C", "print_as": "C", "mass": 12.0, "charge": 0.0{}}}
  ],{}
  "MixingRule": "Lorentz-Berthelot",
  "TruncationMethod": "shifted",
  "CutOffVDW": 11.8
}})",
                                              oxygen, carbon, table));
    return ForceField::readForceField(dir.path().string(), "force_field.json");
  };
  const std::optional<ForceField> compact =
      read(R"(, "selfInteraction": {"type": "lennard-jones", "parameters": [79.0, 3.05]})",
           R"(, "selfInteraction": {"type": "lennard-jones", "parameters": [27.0, 2.8]})", "");
  const std::optional<ForceField> table = read("", "", R"(
  "SelfInteractions": [
    {"name": "O", "type": "lennard-jones", "parameters": [79.0, 3.05]},
    {"name": "C", "type": "lennard-jones", "parameters": [27.0, 2.8]}
  ],)");
  ASSERT_TRUE(compact.has_value());
  ASSERT_TRUE(table.has_value());
  ASSERT_EQ(compact->data.size(), 4uz);
  EXPECT_NE(table->data[0].shift, 0.0);
  EXPECT_TRUE(*compact == *table);
}

namespace
{
ForceField angularForceField(std::string_view tail, std::string_view extraFields = "")
{
  TemporaryDirectory dir;
  auto input = forceFieldJson(std::format(R"("FrameworkMoleculeAngularMorse": {{"Terms": [{{"names": ["X", "CH4", "X"],
        "parameters": [120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 5{}]{}}}]}})",
                                          tail, extraFields));
  input.insert(input.find(R"("name": "CH4")"),
               R"("name": "X", "framework": true, "print_to_output": true,
                 "element": "Mg", "print_as": "Mg", "mass": 24.3, "charge": 0.0}, {)");
  input.insert(input.find(R"("name": "CH4", "type")"),
               R"("name": "X", "type": "lennard-jones", "parameters": [90, 3.1]}, {)");
  dir.write("force_field.json", input);
  return ForceField((dir.path() / "force_field.json").string());
}
}  // namespace

TEST(forcefield_options, angular_morse_switch_is_distinct_from_distance_shift)
{
  const auto ff = angularForceField(", 3.25");
  ASSERT_EQ(ff.orientationRows.size(), 1uz);
  EXPECT_DOUBLE_EQ(ff.orientationRows[0].switchOn, 3.25);
  EXPECT_DOUBLE_EQ(ff.orientationRows[0].p[10], 0.0);
  EXPECT_THROW(angularForceField(", 0"), std::runtime_error);
  EXPECT_THROW(angularForceField(", -1"), std::runtime_error);
  EXPECT_THROW(angularForceField(", 5"), std::runtime_error);
  EXPECT_THROW(angularForceField(", 6"), std::runtime_error);
  EXPECT_THROW(angularForceField(", 3.25", R"(, "AngleDependentR0": true)"), std::runtime_error);
}

TEST(forcefield_options, angular_morse_combines_switch_and_shift_via_14_values_or_named_keys)
{
  const auto inline14 = angularForceField(", -0.06, -0.7, 0.08, 3.25");
  const auto named = angularForceField("", R"(, "ShiftParameters": [-0.06, -0.7, 0.08], "SwitchOn": 3.25)");
  const auto mixed13 = angularForceField(", -0.06, -0.7, 0.08", R"(, "SwitchOn": 3.25)");
  const auto mixed11 = angularForceField(", 3.25", R"(, "ShiftParameters": [-0.06, -0.7, 0.08])");
  ASSERT_EQ(inline14.orientationRows.size(), 1uz);
  EXPECT_DOUBLE_EQ(inline14.orientationRows[0].switchOn, 3.25);
  EXPECT_DOUBLE_EQ(inline14.orientationRows[0].p[10], -0.06);
  EXPECT_DOUBLE_EQ(inline14.orientationRows[0].p[11], -0.7);
  EXPECT_DOUBLE_EQ(inline14.orientationRows[0].p[12], 0.08);
  EXPECT_EQ(named.orientationRows, inline14.orientationRows);
  EXPECT_EQ(mixed13.orientationRows, inline14.orientationRows);
  EXPECT_EQ(mixed11.orientationRows, inline14.orientationRows);
  EXPECT_THROW(angularForceField(", 3.25", R"(, "SwitchOn": 3.25)"), std::runtime_error);
  EXPECT_THROW(angularForceField(", -0.06, -0.7, 0.08", R"(, "ShiftParameters": [-0.06, -0.7, 0.08])"),
               std::runtime_error);
  EXPECT_THROW(angularForceField("", R"(, "SwitchOn": 6)"), std::runtime_error);
  EXPECT_THROW(angularForceField("", R"(, "ShiftParameters": [-0.06, -0.7])"), std::runtime_error);
}

// The force field has one version after RASPA 3.1.0, whatever it holds: the guest-field flag, the orientation rows
// and the PHAST settings are in every file. (During the development each addition had a number of its own, up to 6,
// and the layouts of the MBX fork a tag in the upper bytes; none of those was in a release.)
TEST(forcefield_options, angular_morse_switch_round_trip_has_one_version_after_the_release)
{
  TemporaryDirectory tmp;
  const auto file = tmp.path() / "force-field.bin";
  auto roundTrip = [&](const ForceField& ff)
  {
    {
      std::ofstream stream(file, std::ios::binary);
      Archive<std::ofstream> archive(stream);
      archive << ff;
    }
    std::ifstream stream(file, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    std::uint64_t actual{};
    archive >> actual;
    ASSERT_EQ(actual, 2u);
    stream.seekg(0);
    ForceField restored;
    archive >> restored;
    // nothing may be left over
    EXPECT_TRUE(stream.good());
    EXPECT_EQ(stream.peek(), std::char_traits<char>::eof());
    EXPECT_EQ(restored.orientationRows, ff.orientationRows);
    EXPECT_EQ(restored.useEwaldGuestPolarization, ff.useEwaldGuestPolarization);
    EXPECT_EQ(restored.phastMBD, ff.phastMBD);
    EXPECT_EQ(restored.phastMutualPolarization, ff.phastMutualPolarization);
    EXPECT_DOUBLE_EQ(restored.phastMBDDamping, ff.phastMBDDamping);
  };
  roundTrip(parse("").value());
  roundTrip(angularForceField(""));
  roundTrip(angularForceField(", -0.06, -0.7, 0.08"));
  roundTrip(angularForceField(", 3.25"));
  roundTrip(angularForceField(", -0.06, -0.7, 0.08, 3.25"));
  ForceField guestField = parse("").value();
  guestField.useEwaldGuestPolarization = true;
  roundTrip(guestField);
  ForceField phast = parse("").value();
  phast.phastMBD = true;
  phast.phastMutualPolarization = true;
  phast.phastMBDDamping = 2.5;
  roundTrip(phast);
}

namespace
{
std::string archiveBytes(const std::filesystem::path& file, const ForceField& ff)
{
  {
    std::ofstream stream(file, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << ff;
  }
  std::ifstream stream(file, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(stream), {});
}

std::string withVersion(std::string bytes, std::uint64_t version)
{
  std::memcpy(bytes.data(), &version, sizeof(version));
  return bytes;
}
}  // namespace

// A file of RASPA 3.1.0 is the same without the guest-field flag after the polarization flags and without what
// follows the mixing rule (the rows and the PHAST settings). The flag is found as the one byte in which two files
// differ that differ in nothing else.
TEST(forcefield_options, the_layout_of_the_release_is_read_without_what_was_added_since)
{
  TemporaryDirectory tmp;
  const auto file = tmp.path() / "force-field.bin";
  ForceField plain = parse("").value();
  ForceField flagged = plain;
  flagged.useEwaldGuestPolarization = true;
  const std::string off = archiveBytes(file, plain);
  const std::string on = archiveBytes(file, flagged);
  ASSERT_EQ(off.size(), on.size());
  std::vector<std::size_t> different;
  for (std::size_t i = 0; i < off.size(); ++i)
    if (off[i] != on[i]) different.push_back(i);
  ASSERT_EQ(different.size(), 1uz);

  // (the number of rows, and the two PHAST flags, the damping and the GPU flag)
  const std::size_t added = sizeof(std::uint64_t) + 3 * sizeof(bool) + sizeof(double);
  std::string released = on;
  released.resize(released.size() - added);
  released.erase(different.front(), 1);
  released = withVersion(released, 1);
  {
    std::ofstream stream(file, std::ios::binary);
    stream.write(released.data(), static_cast<std::streamsize>(released.size()));
  }
  std::ifstream stream(file, std::ios::binary);
  Archive<std::ifstream> archive(stream);
  ForceField restored = angularForceField("");
  restored.useEwaldGuestPolarization = true;
  restored.phastMBD = true;
  archive >> restored;
  EXPECT_TRUE(stream.good());
  EXPECT_EQ(stream.peek(), std::char_traits<char>::eof());
  EXPECT_FALSE(restored.useEwaldGuestPolarization);
  EXPECT_TRUE(restored.orientationRows.empty());
  EXPECT_FALSE(restored.phastMBD);
  EXPECT_EQ(restored.pseudoAtoms.size(), plain.pseudoAtoms.size());
  EXPECT_EQ(restored.potentialEnergySurfaceType, plain.potentialEnergySurfaceType);
  EXPECT_EQ(restored.mixingRule, plain.mixingRule);
  EXPECT_DOUBLE_EQ(restored.cutOffCoulomb, plain.cutOffCoulomb);
}

// The numbers the reader takes are those of a release: 1 (RASPA 3.1.0) and 2. The numbers 3 to 6 of the development
// and the tagged layouts of the MBX fork are refused, and not read as something else.
TEST(forcefield_options, versions_that_were_never_in_a_release_are_refused)
{
  TemporaryDirectory tmp;
  const auto file = tmp.path() / "force-field.bin";
  const std::string bytes = archiveBytes(file, angularForceField(""));
  for (const std::uint64_t version : {std::uint64_t{0}, std::uint64_t{3}, std::uint64_t{6},
                                      std::uint64_t{0x4D42'0000'0000'0001}, std::uint64_t{0x4D42'0000'0000'0002}})
  {
    {
      std::ofstream stream(file, std::ios::binary);
      const std::string changed = withVersion(bytes, version);
      stream.write(changed.data(), static_cast<std::streamsize>(changed.size()));
    }
    std::ifstream stream(file, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    ForceField restored;
    EXPECT_THROW(archive >> restored, std::runtime_error) << version;
  }
}

TEST(forcefield_options, angular_morse_switch_energy_components_and_cartesian_derivatives)
{
  using OrientationKernel::angular;
  const OrientationKernel::AngularMorse raw{120, 2, 2.4, 1, -0.5, 25, 3, 2.3, 4, 5};
  auto p = raw;
  p.switchOn = 3.25;
  const double3 v{-0.4, 1.0, 0.3};
  const double eps = 1e-5;
  for (double r : {2.4, 3.25, 4.125, 4.9, 5.0, 5.1})
  {
    const double3 u{r, 0, 0};
    double m = 0, l = 0, m0 = 0, l0 = 0;
    auto trial = angular(u, v, p, &m, &l);
    auto base = angular(u, v, raw, &m0, &l0);
    const double t = std::clamp((r - p.switchOn) / (p.cutoff - p.switchOn), 0.0, 1.0);
    const double s = 1.0 - t * t * t * (10.0 - 15.0 * t + 6.0 * t * t);
    EXPECT_NEAR(trial.energy, s * base.energy, 1e-12);
    EXPECT_NEAR(m, s * m0, 1e-12);
    EXPECT_NEAR(l, s * l0, 1e-12);
    EXPECT_NEAR(trial.energy, m + l, 1e-12);
    for (const double3 e : {double3{1, 0, 0}, double3{0, 1, 0}, double3{0, 0, 1}})
    {
      double du = (angular(u + e * eps, v, p).energy - angular(u - e * eps, v, p).energy) / (2 * eps);
      double dv = (angular(u, v + e * eps, p).energy - angular(u, v - e * eps, p).energy) / (2 * eps);
      EXPECT_NEAR(double3::dot(trial.first, e), du, 1e-6);
      EXPECT_NEAR(double3::dot(trial.second, e), dv, 1e-6);
    }
  }
}

// A value of the wrong type was passed over without a word, and the run went on with the default: a cut-off given
// as the string "12.0" left the cut-off at 12 only because that is the default, and tail-correction pairs given as
// an object were not applied.
TEST(forcefield_options, values_of_the_wrong_type_are_refused)
{
  EXPECT_THROW(parse(R"("CutOffCoulomb": "14.0")"), std::runtime_error);
  EXPECT_THROW(parse(R"("CutOffFrameworkVDW": true)"), std::runtime_error);
  EXPECT_THROW(parse(R"("CutOffMoleculeVDW": [10.0])"), std::runtime_error);
  EXPECT_THROW(parse(R"("CutOff": "automatic")"), std::runtime_error);
  EXPECT_THROW(parse(R"("EwaldPrecision": true)"), std::runtime_error);
  EXPECT_THROW(parse(R"("EwaldParameters": 0.3)"), std::runtime_error);
  EXPECT_THROW(parse(R"("TailCorrectionPairs": {"CH4": "CH4"})"), std::runtime_error);
  EXPECT_THROW(parse(R"("NoTailCorrectionPairs": "CH4")"), std::runtime_error);
  EXPECT_THROW(parse(R"("ShiftedPotentialPairs": 1)"), std::runtime_error);
  EXPECT_THROW(parse(R"("TruncatedPotentialPairs": "CH4")"), std::runtime_error);

  // the forms that are read
  std::optional<ForceField> forceField = parse(R"("CutOffCoulomb": 14.0, "EwaldPrecision": "High")");
  ASSERT_TRUE(forceField.has_value());
  EXPECT_DOUBLE_EQ(forceField->cutOffCoulomb, 14.0);
  EXPECT_NO_THROW(parse(R"("CutOffCoulomb": "auto")"));
  EXPECT_NO_THROW(parse(R"("CutOffMoleculeVDW": "auto", "CutOffFrameworkVDW": 11.0)"));
}

// Two force fields that differ only in whether a cut-off is automatic (half the box at run time) are not the same
// force field: the cut-off of one follows the box and that of the other does not, although the stored values agree
// at the moment. The flags were not compared.
TEST(forcefield_options, equality_compares_the_automatic_cutoff_flags)
{
  const ForceField a({{"CH4", false, 16.04, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                     ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  for (bool ForceField::* flag : {&ForceField::cutOffFrameworkVDWAutomatic, &ForceField::cutOffMoleculeVDWAutomatic,
                                  &ForceField::cutOffCoulombAutomatic})
  {
    ForceField b = a;
    EXPECT_TRUE(a == b);
    b.*flag = !(b.*flag);
    EXPECT_FALSE(a == b);
    EXPECT_FALSE(b == a);
  }
}

// An alpha of zero in 'EwaldParameters' is the Wolf or the damped shifted-force method without damping, and is read
// when the force field names one of these methods. It is no Ewald summation: there it is refused, also when the
// method is chosen after the force field was read.
TEST(forcefield_options, an_alpha_of_zero_is_read_for_the_damped_cutoff_methods_only)
{
  for (const std::string_view method : {"Wolf", "DampedShiftedForce"})
  {
    std::optional<ForceField> forceField{};
    ASSERT_NO_THROW(forceField = parse(std::format(R"("ChargeMethod": "{}", "EwaldParameters": [0.0, 1, 1, 1])",
                                                   method)))
        << method;
    ASSERT_TRUE(forceField.has_value()) << method;
    EXPECT_EQ(forceField->EwaldAlpha, 0.0);
    EXPECT_NO_THROW(forceField->initializeEwaldParameters(SimulationBox(30.0, 30.0, 30.0))) << method;

    forceField->chargeMethod = ForceField::ChargeMethod::Ewald;
    EXPECT_THROW(forceField->initializeEwaldParameters(SimulationBox(30.0, 30.0, 30.0)), std::runtime_error) << method;
  }
  EXPECT_THROW(parse(R"("EwaldParameters": [0.0, 1, 1, 1])"), std::runtime_error);
  EXPECT_THROW(parse(R"("ChargeMethod": "Ewald", "EwaldParameters": [0.0, 1, 1, 1])"), std::runtime_error);
  EXPECT_THROW(parse(R"("ChargeMethod": "None", "EwaldParameters": [0.0, 1, 1, 1])"), std::runtime_error);
  EXPECT_THROW(parse(R"("ChargeMethod": "Wolf", "EwaldParameters": [-0.1, 1, 1, 1])"), std::runtime_error);
  // a positive alpha is read for every method, as before
  EXPECT_NO_THROW(parse(R"("EwaldParameters": [0.25, 6, 6, 6])"));
  EXPECT_NO_THROW(parse(R"("ChargeMethod": "Wolf", "EwaldParameters": [0.25, 1, 1, 1])"));
}
