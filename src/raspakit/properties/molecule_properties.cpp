module;

module property_molecule_properties;

import std;

import archive;
import finite_value;
import double3;
import atom;
import component;
import molecule_property_settings;
import bond_potential;
import averages;

namespace
{

// Equilibrium length of a bond potential, or nothing where the potential does not say one (the caller then takes
// the length of the bond in the reference geometry of the molecule).
// It was the lowest point of the energy on a grid of 1024 points from 5/1024 to 5 Angstrom, for every type but a
// Fixed bond. That is the first point of the grid, 0.005 Angstrom, for a bond without a potential (its energy is
// zero everywhere) and for a Buckingham bond (which falls to minus infinity towards zero, below its well); it is
// 5 Angstrom for the bond of a coarse-grained chain that is longer than that; and for every other bond it is the
// reference distance rounded to the grid. The contour length built from these is the R_max of the Kuhn length and
// of the number of Kuhn segments, and the default range of the end-to-end and radius-of-gyration histograms: one
// bond of 0.005 Angstrom in place of 1.5 in each of them made the first 300 times too large and the second 90000
// times too small.
// The types that carry their equilibrium distance give it as it is: the reference distance of the harmonic,
// restrained harmonic, quartic and MM3 forms and of Morse, the minimum 2^(1/6) sigma and (2A/B)^(1/6) of the two
// Lennard-Jones forms. A Buckingham bond has no closed form: its well is looked for as the lowest minimum that
// has higher energy on both sides (which the fall towards zero has not), and refined through its neighbours.
// A core-shell spring has its minimum at zero, which is its length.
std::optional<double> bondEquilibriumLength(const BondPotential &bond)
{
  const auto positive = [](double length) -> std::optional<double>
  {
    if (!isFiniteValue(length) || !(length > 0.0)) return std::nullopt;
    return length;
  };

  switch (bond.type)
  {
    case BondType::None:
      return std::nullopt;
    case BondType::Fixed:
      return positive(bond.parameters[0]);
    case BondType::CoreShellSpring:
      return 0.0;
    case BondType::Harmonic:
    case BondType::RestrainedHarmonic:
    case BondType::Quartic:
    case BondType::CFF_Quartic:
    case BondType::MM3:
      return positive(bond.parameters[1]);
    case BondType::Morse:
      return positive(bond.parameters[2]);
    case BondType::LennardJones:
      return positive(std::pow(2.0, 1.0 / 6.0) * bond.parameters[1]);
    case BondType::LJ_12_6:
      if (!(bond.parameters[0] > 0.0) || !(bond.parameters[1] > 0.0)) return std::nullopt;
      return positive(std::pow(2.0 * bond.parameters[0] / bond.parameters[1], 1.0 / 6.0));
    case BondType::Buckingham:
    {
      constexpr double firstLength = 0.5;
      constexpr double spacing = 0.005;
      constexpr std::size_t numberOfGridPoints = 3900;  // up to 20 Angstrom
      const auto energyAt = [&](std::size_t i)
      {
        const double r = firstLength + spacing * static_cast<double>(i);
        return bond.calculateEnergy(double3(0.0, 0.0, 0.0), double3(r, 0.0, 0.0));
      };
      std::optional<double> bestLength{};
      double bestEnergy = std::numeric_limits<double>::max();
      double previous = energyAt(0);
      double current = energyAt(1);
      for (std::size_t i = 1; i + 1 < numberOfGridPoints; ++i)
      {
        const double next = energyAt(i + 1);
        if (isFiniteValue(previous) && isFiniteValue(current) && isFiniteValue(next) && current <= previous &&
            current <= next && (current < previous || current < next) && current < bestEnergy)
        {
          bestEnergy = current;
          // the lowest point of the parabola through the three
          const double curvature = previous - 2.0 * current + next;
          const double offset = curvature > 0.0 ? 0.5 * (previous - next) / curvature : 0.0;
          bestLength = firstLength + spacing * (static_cast<double>(i) + std::clamp(offset, -1.0, 1.0));
        }
        previous = current;
        current = next;
      }
      return bestLength;
    }
    default:
      return std::nullopt;
  }
}

}  // namespace

double contourLength(const Component &component, const std::array<std::size_t, 2> &ends)
{
  std::vector<std::size_t> path = component.connectivityTable.shortestPath(ends[0], ends[1]);
  double length = 0.0;
  for (std::size_t i = 1; i < path.size(); ++i)
  {
    std::size_t atomA = path[i - 1];
    std::size_t atomB = path[i];
    auto match = std::find_if(component.intraMolecularPotentials.bonds.begin(),
                              component.intraMolecularPotentials.bonds.end(),
                              [&](const BondPotential &bond)
                              {
                                return (bond.identifiers[0] == atomA && bond.identifiers[1] == atomB) ||
                                       (bond.identifiers[0] == atomB && bond.identifiers[1] == atomA);
                              });
    // (the length of the reference geometry for a bond without a potential in the list, and for one whose
    // potential has no equilibrium length to give)
    const std::optional<double> equilibriumLength =
        match != component.intraMolecularPotentials.bonds.end() ? bondEquilibriumLength(*match) : std::nullopt;
    if (equilibriumLength.has_value())
    {
      length += equilibriumLength.value();
    }
    else
    {
      double referenceLength = (component.atoms[atomA].position - component.atoms[atomB].position).length();
      length += referenceLength > 1e-6 ? referenceLength : 1.54;
    }
  }
  return length;
}

PropertyMoleculeProperties::PropertyMoleculeProperties(std::size_t numberOfBlocks,
                                                       const std::vector<Component> &components)
    : numberOfBlocks(numberOfBlocks),
      numberOfComponents(components.size()),
      settingsPerComponent(components.size()),
      deltaBondPerComponent(components.size()),
      deltaBendPerComponent(components.size()),
      deltaTorsionPerComponent(components.size()),
      numberOfBondsPerComponent(components.size()),
      numberOfBendsPerComponent(components.size()),
      numberOfTorsionsPerComponent(components.size()),
      endToEndAtomsPerComponent(components.size()),
      endToEndRangePerComponent(components.size()),
      deltaEndToEndPerComponent(components.size()),
      numberOfEndToEndBinsPerComponent(components.size()),
      bondHistogram(numberOfBlocks, std::vector<std::vector<std::vector<double>>>(components.size())),
      bendHistogram(numberOfBlocks, std::vector<std::vector<std::vector<double>>>(components.size())),
      torsionHistogram(numberOfBlocks, std::vector<std::vector<std::vector<double>>>(components.size())),
      endToEndHistogram(numberOfBlocks, std::vector<std::vector<std::vector<double>>>(components.size())),
      endToEndSum(numberOfBlocks, std::vector<double>(components.size())),
      endToEndSquaredSum(numberOfBlocks, std::vector<double>(components.size())),
      numberOfCounts(numberOfBlocks, std::vector<double>(components.size())),
      totalNumberOfCounts(components.size())
{
  for (std::size_t c = 0; c < components.size(); ++c)
  {
    const Component &component = components[c];
    if (!component.moleculePropertiesSettings.has_value()) continue;

    MoleculePropertiesSettings settings = component.moleculePropertiesSettings.value();
    settings.sampleEvery = std::max<std::size_t>(1, settings.sampleEvery);
    // a writing interval of zero was a modulo by zero at the first write
    if (settings.writeEvery.has_value() && settings.writeEvery.value() == 0uz)
    {
      throw std::runtime_error(
          std::format("[Molecule properties]: component '{}': the writing interval must be at least 1\n", component.name));
    }
    // a bond range of zero is a bin width of zero; a negative end-to-end range cast to a negative bin count
    if (!isFiniteValue(settings.bondRange) || !(settings.bondRange > 0.0) ||
        (settings.endToEndRange.has_value() &&
         (!isFiniteValue(settings.endToEndRange.value()) || !(settings.endToEndRange.value() > 0.0))))
    {
      throw std::runtime_error(std::format(
          "[Molecule properties]: component '{}': the bond and end-to-end ranges must be positive\n", component.name));
    }
    settings.numberOfBins = std::max<std::size_t>(1, settings.numberOfBins);
    settingsPerComponent[c] = settings;

    const std::size_t bins = settings.numberOfBins;
    deltaBondPerComponent[c] = settings.bondRange / static_cast<double>(bins);
    deltaBendPerComponent[c] = bendRange / static_cast<double>(bins);
    deltaTorsionPerComponent[c] = torsionRange / static_cast<double>(bins);

    numberOfBondsPerComponent[c] = component.intraMolecularPotentials.bonds.size();
    numberOfBendsPerComponent[c] = component.intraMolecularPotentials.bends.size();
    numberOfTorsionsPerComponent[c] = component.intraMolecularPotentials.torsions.size();

    endToEndAtomsPerComponent[c] = component.endToEndAtoms;
    if (endToEndAtomsPerComponent[c].has_value())
    {
      // Default range: the contour length between the ends (every reachable distance fits; bonds
      // stretching beyond their summed equilibria are astronomically rare and land in the last bin's
      // out-of-range discard, exactly like the other histograms). The range grows with the chain
      // length, so the histogram is sized by a bin width: ceil(range / width) bins of exactly that
      // width, the last one closing at or just beyond the requested range.
      if (!(settings.endToEndBinWidth > 0.0))
      {
        throw std::runtime_error(
            std::format("[Input reader]: component '{}': 'BinWidthEndToEndMoleculeProperties' ({}) must be positive\n",
                        component.name, settings.endToEndBinWidth));
      }
      const double requestedRange = settings.endToEndRange.has_value()
                                        ? settings.endToEndRange.value()
                                        : 1.05 * contourLength(component, endToEndAtomsPerComponent[c].value());
      deltaEndToEndPerComponent[c] = settings.endToEndBinWidth;
      numberOfEndToEndBinsPerComponent[c] =
          std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(requestedRange / settings.endToEndBinWidth)));
      endToEndRangePerComponent[c] =
          static_cast<double>(numberOfEndToEndBinsPerComponent[c]) * deltaEndToEndPerComponent[c];
    }

    if (numberOfBondsPerComponent[c] == 0 && numberOfBendsPerComponent[c] == 0 &&
        numberOfTorsionsPerComponent[c] == 0 && !endToEndAtomsPerComponent[c].has_value())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'ComputeMoleculeProperties' is set for component '{}', which has no flexible bonds, "
          "bends or torsions and no end-to-end atoms to sample\n",
          component.name));
    }

    for (std::size_t b = 0; b < numberOfBlocks; ++b)
    {
      bondHistogram[b][c] = std::vector<std::vector<double>>(numberOfBondsPerComponent[c], std::vector<double>(bins));
      bendHistogram[b][c] = std::vector<std::vector<double>>(numberOfBendsPerComponent[c], std::vector<double>(bins));
      torsionHistogram[b][c] =
          std::vector<std::vector<double>>(numberOfTorsionsPerComponent[c], std::vector<double>(bins));
      endToEndHistogram[b][c] = std::vector<std::vector<double>>(
          endToEndAtomsPerComponent[c].has_value() ? 1 : 0, std::vector<double>(numberOfEndToEndBinsPerComponent[c]));
    }
  }
}

void PropertyMoleculeProperties::sample(const std::vector<Component> &components,
                                        const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                                        std::span<const Atom> moleculeAtoms, std::size_t currentCycle,
                                        std::size_t block, double weight)
{
  if (moleculeAtoms.empty()) return;

  std::size_t offset{0};
  for (std::size_t c = 0; c < components.size(); ++c)
  {
    std::size_t numberOfAtoms = components[c].atoms.size();
    std::size_t numberOfMolecules = numberOfMoleculesPerComponent[c];

    if (!isSampled(c) || currentCycle % sampleEvery(c) != 0uz)
    {
      offset += numberOfAtoms * numberOfMolecules;
      continue;
    }

    const std::size_t bins = numberOfBins(c);
    const double deltaBond = deltaBondPerComponent[c];
    const double deltaBend = deltaBendPerComponent[c];
    const double deltaTorsion = deltaTorsionPerComponent[c];

    const auto &bonds = components[c].intraMolecularPotentials.bonds;
    const auto &bends = components[c].intraMolecularPotentials.bends;
    const auto &torsions = components[c].intraMolecularPotentials.torsions;

    for (std::size_t m = 0; m < numberOfMolecules; ++m)
    {
      std::span<const Atom> molecule = moleculeAtoms.subspan(offset, numberOfAtoms);
      offset += numberOfAtoms;
      // A fractional molecule is no member of the ensemble (the CFCMC moves keep it among the integer molecules).
      if (molecule.front().isFractional) continue;

      // Bond lengths [Angstrom].
      for (std::size_t i = 0; i < bonds.size(); ++i)
      {
        double3 dr = molecule[bonds[i].identifiers[0]].position - molecule[bonds[i].identifiers[1]].position;
        double r = dr.length();
        std::size_t bin = static_cast<std::size_t>(r / deltaBond);
        if (bin < bins)
        {
          bondHistogram[block][c][i][bin] += weight;
        }
      }

      // Bend angles [degrees].
      for (std::size_t i = 0; i < bends.size(); ++i)
      {
        double3 dr_ab = molecule[bends[i].identifiers[0]].position - molecule[bends[i].identifiers[1]].position;
        double3 dr_cb = molecule[bends[i].identifiers[2]].position - molecule[bends[i].identifiers[1]].position;
        if (!(dr_ab.length_squared() > 0.0 && dr_cb.length_squared() > 0.0)) continue;
        double cos_theta = double3::dot(dr_ab, dr_cb) / (dr_ab.length() * dr_cb.length());
        cos_theta = std::clamp(cos_theta, -1.0, 1.0);
        double theta = std::acos(cos_theta) * (180.0 / std::numbers::pi);
        // (an angle of exactly 180 degrees, as of a linear molecule, is in the last bin: it was past the end
        // and dropped)
        std::size_t bin = std::min(static_cast<std::size_t>(theta / deltaBend), bins - 1uz);
        if (bin < bins)
        {
          bendHistogram[block][c][i][bin] += weight;
        }
      }

      // Torsion (dihedral) angles [degrees], protein convention with sign in [-180, 180].
      for (std::size_t i = 0; i < torsions.size(); ++i)
      {
        double3 posA = molecule[torsions[i].identifiers[0]].position;
        double3 posB = molecule[torsions[i].identifiers[1]].position;
        double3 posC = molecule[torsions[i].identifiers[2]].position;
        double3 posD = molecule[torsions[i].identifiers[3]].position;

        double3 Dab = posA - posB;
        if (!((posC - posB).length_squared() > 0.0)) continue;
        double3 Dcb = (posC - posB).normalized();
        double3 Ddc = posD - posC;

        double dot_ab = double3::dot(Dab, Dcb);
        double dot_dc = double3::dot(Ddc, Dcb);

        if (double3::cross(Dab, Dcb).length_squared() <= 1.e-24 * Dab.length_squared() ||
            double3::cross(Ddc, Dcb).length_squared() <= 1.e-24 * Ddc.length_squared()) continue;
        double3 dr = (Dab - dot_ab * Dcb).normalized();
        double3 ds = (Ddc - dot_dc * Dcb).normalized();

        double cos_phi = std::clamp(double3::dot(dr, ds), -1.0, 1.0);
        // IUPAC sign: positive when, looking from B to C, A turns clockwise onto D (sign of b1 . (b2 x b3), with
        // b1 = B - A, b2 = C - B, b3 = D - C); as AMBER, CHARMM and LAMMPS. The dot product below is minus that.
        double sign = -double3::dot(Dcb, double3::cross(double3::cross(Dab, Dcb), double3::cross(Dcb, Ddc)));
        double phi = std::copysign(std::acos(cos_phi), sign) * (180.0 / std::numbers::pi);

        // (as is a torsion of exactly +180 degrees)
        std::size_t bin = std::min(static_cast<std::size_t>((phi + 0.5 * torsionRange) / deltaTorsion), bins - 1uz);
        if (bin < bins)
        {
          torsionHistogram[block][c][i][bin] += weight;
        }
      }

      // End-to-end distance [Angstrom]. Positions are stored unwrapped (as the bond lengths above
      // rely on), so the plain difference is the physical distance.
      if (endToEndAtomsPerComponent[c].has_value())
      {
        const std::array<std::size_t, 2> &ends = endToEndAtomsPerComponent[c].value();
        double r = (molecule[ends[0]].position - molecule[ends[1]].position).length();
        std::size_t bin = static_cast<std::size_t>(r / deltaEndToEndPerComponent[c]);
        if (bin < numberOfEndToEndBinsPerComponent[c])
        {
          endToEndHistogram[block][c][0][bin] += weight;
        }
        endToEndSum[block][c] += weight * r;
        endToEndSquaredSum[block][c] += weight * r * r;
      }

      numberOfCounts[block][c] += weight;
    }

    totalNumberOfCounts[c] += 1.0;
  }
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>> PropertyMoleculeProperties::result(
    const std::vector<std::vector<std::vector<std::vector<double>>>> &histogram, std::size_t component,
    std::size_t index, double delta, double rangeStart) const
{
  const std::size_t numberOfBins = histogram[0][component][index].size();
  std::vector<double> bins(numberOfBins);
  for (std::size_t bin = 0; bin != numberOfBins; ++bin)
  {
    bins[bin] = rangeStart + (static_cast<double>(bin) + 0.5) * delta;
  }

  // Overall (block-combined) probability density.
  double totalSamples{0.0};
  std::vector<double> summedBlocks(numberOfBins);
  for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
  {
    totalSamples += numberOfCounts[blockIndex][component];
    for (std::size_t bin = 0; bin != numberOfBins; ++bin)
    {
      summedBlocks[bin] += histogram[blockIndex][component][index][bin];
    }
  }

  std::vector<double> average(numberOfBins);
  if (totalSamples > 0.0)
  {
    for (std::size_t bin = 0; bin != numberOfBins; ++bin)
    {
      average[bin] = summedBlocks[bin] / (totalSamples * delta);
    }
  }

  // Block averages for the confidence interval.

  std::vector<double> sumOfSquares(numberOfBins);
  std::size_t numberOfSamples{0};
  for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
  {
    if (numberOfCounts[blockIndex][component] > 0.0)
    {
      for (std::size_t bin = 0; bin != numberOfBins; ++bin)
      {
        double blockAverage =
            histogram[blockIndex][component][index][bin] / (numberOfCounts[blockIndex][component] * delta);
        double value = blockAverage - average[bin];
        sumOfSquares[bin] += value * value;
      }
      ++numberOfSamples;
    }
  }

  std::vector<double> confidenceIntervalError(numberOfBins);
  if (numberOfSamples >= 3)
  {
    // the blocks without samples do not take part: the statistics are of the numberOfSamples blocks
    const std::size_t degreesOfFreedom = numberOfSamples - 1;
    const double intermediateStandardNormalDeviate = studentTCriticalValue(degreesOfFreedom);
    for (std::size_t bin = 0; bin != numberOfBins; ++bin)
    {
      double standardDeviation = std::sqrt(sumOfSquares[bin] / static_cast<double>(degreesOfFreedom));
      double standardError = standardDeviation / std::sqrt(static_cast<double>(numberOfSamples));
      confidenceIntervalError[bin] = intermediateStandardNormalDeviate * standardError;
    }
  }

  return {bins, average, confidenceIntervalError};
}

void PropertyMoleculeProperties::writeOutput(std::size_t systemId, const std::vector<Component> &components,
                                             std::size_t currentCycle)
{
  bool anything = false;
  for (std::size_t c = 0; c < numberOfComponents; ++c)
  {
    anything = anything || (isSampled(c) && writeEvery(c).has_value() && currentCycle % writeEvery(c).value() == 0uz);
  }
  if (!anything) return;

  std::filesystem::create_directory("molecule_properties");

  for (std::size_t c = 0; c < components.size() && c < numberOfComponents; ++c)
  {
    if (!isSampled(c)) continue;
    if (!writeEvery(c).has_value() || currentCycle % writeEvery(c).value() != 0uz) continue;

    const std::size_t numberOfBins = this->numberOfBins(c);
    const double deltaBond = deltaBondPerComponent[c];
    const double deltaBend = deltaBendPerComponent[c];
    const double deltaTorsion = deltaTorsionPerComponent[c];

    const auto &bonds = components[c].intraMolecularPotentials.bonds;
    for (std::size_t i = 0; i < bonds.size(); ++i)
    {
      std::ofstream stream(std::format("molecule_properties/bond_{}_{}_{}.s{}.txt", components[c].name,
                                       bonds[i].identifiers[0], bonds[i].identifiers[1], systemId));
      stream << std::format("# bond-length histogram, component: {}, number of counts: {}\n", components[c].name,
                            totalNumberOfCounts[c]);
      stream << "# column 1: bond length [Angstrom]\n";
      stream << "# column 2: probability density [1/Angstrom]\n";
      stream << "# column 3: probability density error [1/Angstrom]\n";

      auto [values, average, error] = result(bondHistogram, c, i, deltaBond, 0.0);
      for (std::size_t bin = 0; bin != numberOfBins; ++bin)
      {
        stream << std::format("{} {} {}\n", values[bin], average[bin], error[bin]);
      }
    }

    const auto &bends = components[c].intraMolecularPotentials.bends;
    for (std::size_t i = 0; i < bends.size(); ++i)
    {
      std::ofstream stream(std::format("molecule_properties/bend_{}_{}_{}_{}.s{}.txt", components[c].name,
                                       bends[i].identifiers[0], bends[i].identifiers[1], bends[i].identifiers[2],
                                       systemId));
      stream << std::format("# bend-angle histogram, component: {}, number of counts: {}\n", components[c].name,
                            totalNumberOfCounts[c]);
      stream << "# column 1: bend angle [degrees]\n";
      stream << "# column 2: probability density [1/degrees]\n";
      stream << "# column 3: probability density error [1/degrees]\n";

      auto [values, average, error] = result(bendHistogram, c, i, deltaBend, 0.0);
      for (std::size_t bin = 0; bin != numberOfBins; ++bin)
      {
        stream << std::format("{} {} {}\n", values[bin], average[bin], error[bin]);
      }
    }

    const auto &torsions = components[c].intraMolecularPotentials.torsions;
    for (std::size_t i = 0; i < torsions.size(); ++i)
    {
      std::ofstream stream(std::format("molecule_properties/torsion_{}_{}_{}_{}_{}.s{}.txt", components[c].name,
                                       torsions[i].identifiers[0], torsions[i].identifiers[1],
                                       torsions[i].identifiers[2], torsions[i].identifiers[3], systemId));
      stream << std::format("# torsion-angle histogram, component: {}, number of counts: {}\n", components[c].name,
                            totalNumberOfCounts[c]);
      stream << "# column 1: torsion angle [degrees]\n";
      stream << "# column 2: probability density [1/degrees]\n";
      stream << "# column 3: probability density error [1/degrees]\n";

      auto [values, average, error] = result(torsionHistogram, c, i, deltaTorsion, -0.5 * torsionRange);
      for (std::size_t bin = 0; bin != numberOfBins; ++bin)
      {
        stream << std::format("{} {} {}\n", values[bin], average[bin], error[bin]);
      }
    }

    if (endToEndAtomsPerComponent[c].has_value())
    {
      const std::array<std::size_t, 2> &ends = endToEndAtomsPerComponent[c].value();

      // Block average and confidence interval of a per-molecule moment accumulator.
      auto momentStatistics = [&](const std::vector<std::vector<double>> &accumulator) -> std::pair<double, double>
      {
        double totalSamples{0.0}, totalSum{0.0};
        for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
        {
          totalSamples += numberOfCounts[blockIndex][c];
          totalSum += accumulator[blockIndex][c];
        }
        double mean = totalSamples > 0.0 ? totalSum / totalSamples : 0.0;

        double sumOfSquares{0.0};
        std::size_t numberOfSamples{0};
        for (std::size_t blockIndex = 0; blockIndex != numberOfBlocks; ++blockIndex)
        {
          if (numberOfCounts[blockIndex][c] > 0.0)
          {
            double value = accumulator[blockIndex][c] / numberOfCounts[blockIndex][c] - mean;
            sumOfSquares += value * value;
            ++numberOfSamples;
          }
        }
        double confidenceIntervalError{0.0};
        if (numberOfSamples >= 3)
        {
          // the blocks without samples do not take part: the statistics are of the numberOfSamples blocks
          const std::size_t degreesOfFreedom = numberOfSamples - 1;
          const double intermediateStandardNormalDeviate = studentTCriticalValue(degreesOfFreedom);
          double standardDeviation = std::sqrt(sumOfSquares / static_cast<double>(degreesOfFreedom));
          double standardError = standardDeviation / std::sqrt(static_cast<double>(numberOfSamples));
          confidenceIntervalError = intermediateStandardNormalDeviate * standardError;
        }
        return {mean, confidenceIntervalError};
      };
      auto [meanR, errorR] = momentStatistics(endToEndSum);
      auto [meanR2, errorR2] = momentStatistics(endToEndSquaredSum);

      std::ofstream stream(std::format("molecule_properties/end_to_end_{}_{}_{}.s{}.txt", components[c].name, ends[0],
                                       ends[1], systemId));
      stream << std::format("# end-to-end distance histogram, component: {}, atoms: ({}, {}), number of counts: {}\n",
                            components[c].name, ends[0], ends[1], totalNumberOfCounts[c]);
      stream << std::format("# <R>    = {:g} +/- {:g} [Angstrom]\n", meanR, errorR);
      stream << std::format("# <R^2>  = {:g} +/- {:g} [Angstrom^2]\n", meanR2, errorR2);
      stream << std::format("# sqrt(<R^2>) = {:g} [Angstrom]\n", meanR2 > 0.0 ? std::sqrt(meanR2) : 0.0);
      stream << "# column 1: end-to-end distance [Angstrom]\n";
      stream << "# column 2: probability density [1/Angstrom]\n";
      stream << "# column 3: probability density error (95% confidence) [1/Angstrom]\n";

      auto [values, average, error] = result(endToEndHistogram, c, 0, deltaEndToEndPerComponent[c], 0.0);
      for (std::size_t bin = 0; bin != values.size(); ++bin)
      {
        stream << std::format("{} {} {}\n", values[bin], average[bin], error[bin]);
      }
    }
  }
}

std::string PropertyMoleculeProperties::printSettings() const
{
  std::ostringstream stream;

  std::print(stream, "Molecule-properties histograms:\n");
  std::print(stream, "    bend range: 0 - {} [degrees]\n", bendRange);
  std::print(stream, "    torsion range: {} - {} [degrees]\n", -0.5 * torsionRange, 0.5 * torsionRange);
  for (std::size_t c = 0; c < numberOfComponents; ++c)
  {
    if (!isSampled(c)) continue;
    const MoleculePropertiesSettings &settings = settingsPerComponent[c].value();
    std::print(stream, "    component {}: sample every {}", c, settings.sampleEvery);
    if (settings.writeEvery.has_value())
    {
      std::print(stream, ", write every {}", settings.writeEvery.value());
    }
    std::print(stream, ", {} bins, bond range: 0 - {} [Angstrom]\n", settings.numberOfBins, settings.bondRange);
    std::print(stream, "    component {}: {} bonds, {} bends, {} torsions\n", c, numberOfBondsPerComponent[c],
               numberOfBendsPerComponent[c], numberOfTorsionsPerComponent[c]);
    if (endToEndAtomsPerComponent[c].has_value())
    {
      std::print(stream,
                 "    component {}: end-to-end atoms ({}, {}), range: 0 - {:g} [Angstrom], {} bins of {:g} [Angstrom]\n",
                 c, endToEndAtomsPerComponent[c]->at(0), endToEndAtomsPerComponent[c]->at(1),
                 endToEndRangePerComponent[c], numberOfEndToEndBinsPerComponent[c], deltaEndToEndPerComponent[c]);
    }
  }
  std::print(stream, "\n");

  return stream.str();
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyMoleculeProperties &p)
{
  archive << p.versionNumber;

  archive << p.numberOfBlocks;
  archive << p.numberOfComponents;
  archive << p.bendRange;
  archive << p.torsionRange;
  archive << p.settingsPerComponent;
  archive << p.deltaBondPerComponent;
  archive << p.deltaBendPerComponent;
  archive << p.deltaTorsionPerComponent;
  archive << p.numberOfBondsPerComponent;
  archive << p.numberOfBendsPerComponent;
  archive << p.numberOfTorsionsPerComponent;
  archive << p.endToEndAtomsPerComponent;
  archive << p.endToEndRangePerComponent;
  archive << p.deltaEndToEndPerComponent;
  archive << p.numberOfEndToEndBinsPerComponent;
  archive << p.bondHistogram;
  archive << p.bendHistogram;
  archive << p.torsionHistogram;
  archive << p.endToEndHistogram;
  archive << p.endToEndSum;
  archive << p.endToEndSquaredSum;
  archive << p.numberOfCounts;
  archive << p.totalNumberOfCounts;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyMoleculeProperties &p)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > p.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'PropertyMoleculeProperties' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> p.numberOfBlocks;
  archive >> p.numberOfComponents;
  archive >> p.bendRange;
  archive >> p.torsionRange;
  archive >> p.settingsPerComponent;
  archive >> p.deltaBondPerComponent;
  archive >> p.deltaBendPerComponent;
  archive >> p.deltaTorsionPerComponent;
  archive >> p.numberOfBondsPerComponent;
  archive >> p.numberOfBendsPerComponent;
  archive >> p.numberOfTorsionsPerComponent;
  archive >> p.endToEndAtomsPerComponent;
  archive >> p.endToEndRangePerComponent;
  archive >> p.deltaEndToEndPerComponent;
  archive >> p.numberOfEndToEndBinsPerComponent;
  archive >> p.bondHistogram;
  archive >> p.bendHistogram;
  archive >> p.torsionHistogram;
  archive >> p.endToEndHistogram;
  archive >> p.endToEndSum;
  archive >> p.endToEndSquaredSum;
  archive >> p.numberOfCounts;
  archive >> p.totalNumberOfCounts;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyMoleculeProperties: Error in binary restart\n"));
  }
#endif

  return archive;
}
