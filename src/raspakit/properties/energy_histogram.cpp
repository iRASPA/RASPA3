module;

module property_energy_histogram;

import std;

import archive;
import units;
import average_energy_type;

void PropertyEnergyHistogram::addSample(std::size_t blockIndex, std::size_t currentCycle, AverageEnergyType energy,
                                        const double &weight)
{
  // (an interval of zero is no interval: the remainder by it is a division by zero)
  if (sampleEvery == 0uz || currentCycle % sampleEvery != 0uz) return;

  // The scaled index is signed. Casting a negative value to std::size_t is undefined for <= -1
  // and truncates (-1, 0) onto bin 0.
  const double span = std::fabs(valueRange.second - valueRange.first);
  auto accumulate = [&](double value, double AverageEnergyType::*channel)
  {
    if (!(span > 0.0)) return;
    const double scaled = (value - valueRange.first) * static_cast<double>(numberOfBins) / span;
    if (scaled < 0.0 || scaled >= static_cast<double>(numberOfBins)) return;
    histogram(blockIndex, 0, static_cast<std::size_t>(scaled)).*channel += weight;
  };
  accumulate(energy.totalEnergy, &AverageEnergyType::totalEnergy);
  accumulate(energy.VanDerWaalsEnergy, &AverageEnergyType::VanDerWaalsEnergy);
  accumulate(energy.CoulombEnergy, &AverageEnergyType::CoulombEnergy);
  accumulate(energy.polarizationEnergy, &AverageEnergyType::polarizationEnergy);

  histogram.addCount(blockIndex, weight);
}

std::tuple<std::vector<double>, std::vector<AverageEnergyType>, std::vector<AverageEnergyType>>
PropertyEnergyHistogram::result() const
{
  auto [average, confidenceIntervalError] = histogram.average(0);
  return {bins(), average, confidenceIntervalError};
}

void PropertyEnergyHistogram::writeOutput(std::size_t systemId, std::size_t currentCycle)
{
  if (!writeEvery.has_value()) return;
  if (writeEvery.value() == 0uz || currentCycle % writeEvery.value() != 0uz) return;

  std::filesystem::create_directory("energy_histogram");

  std::ofstream stream_output(std::format("energy_histogram/energy_histogram.s{}.txt", systemId));

  stream_output << std::format("# energy_histogram, number of counts: {}\n", histogram.totalNumberOfCounts);
  stream_output << std::format("# column 1: energy [{}]\n", Units::displayedUnitOfEnergyString);
  stream_output << "# column 2: total energy histogram [-]\n";
  stream_output << "# column 3: total energy histogram error [-]\n";
  stream_output << "# column 4: VDW energy histogram [-]\n";
  stream_output << "# column 5: VDW energy histogram error [-]\n";
  stream_output << "# column 6: Coulombic energy histogram [-]\n";
  stream_output << "# column 7: Coulombic energy histogram error [-]\n";
  stream_output << "# column 8: Polarization energy histogram [-]\n";
  stream_output << "# column 9: Polarization energy histogram error [-]\n";

  auto [energies, average, error] = result();

  for (std::size_t bin = 0; bin != numberOfBins; ++bin)
  {
    // the channels are histograms of their own energies: a bin can hold Van der Waals, Coulomb or polarization
    // counts with no total-energy count (the rows were written for the total energy only)
    if (average[bin].totalEnergy > 0.0 || average[bin].VanDerWaalsEnergy > 0.0 || average[bin].CoulombEnergy > 0.0 ||
        average[bin].polarizationEnergy > 0.0)
    {
      stream_output << std::format("{} {} {} {} {} {} {} {} {}\n", energies[bin],
          average[bin].totalEnergy, error[bin].totalEnergy, average[bin].VanDerWaalsEnergy, error[bin].VanDerWaalsEnergy,
          average[bin].CoulombEnergy, error[bin].CoulombEnergy, average[bin].polarizationEnergy, error[bin].polarizationEnergy);
    }
  }
}


std::vector<double> PropertyEnergyHistogram::bins() const
{
  // in Kelvin, as the range was given: the range is held in internal energy units, and the bins were returned in
  // those (to the Python bindings as well), off by the conversion factor from the range of the constructor
  std::vector<double> bins(numberOfBins);
  for (std::size_t bin = 0; bin != numberOfBins; ++bin)
  {
    bins[bin] = Units::EnergyToKelvin * (static_cast<double>(bin) * std::fabs(valueRange.second - valueRange.first) /
                                             static_cast<double>(numberOfBins) +
                                         valueRange.first);
  }
  return bins;
}

std::string PropertyEnergyHistogram::printSettings() const
{
  std::ostringstream stream;

  std::print(stream, "Energy histogram:\n");
  std::print(stream, "    sample every: {}\n", sampleEvery);
  if(writeEvery.has_value())
  {
    std::print(stream, "    write every: {}\n", writeEvery.value());
  }
  std::print(stream, "    number of bins: {}\n", numberOfBins);
  // the range is held in internal energy units, like the sampled energies
  std::print(stream, "    valueRange: ({}) - ({}) [{}]\n", valueRange.first * Units::EnergyToKelvin,
             valueRange.second * Units::EnergyToKelvin, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyEnergyHistogram &hist)
{
  archive << hist.versionNumber;

  archive << hist.numberOfBins;
  archive << hist.valueRange;
  archive << hist.sampleEvery;
  archive << hist.writeEvery;
  archive << hist.histogram;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyEnergyHistogram &hist)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > hist.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'EnergyHistogram' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> hist.numberOfBins;
  archive >> hist.valueRange;
  archive >> hist.sampleEvery;
  archive >> hist.writeEvery;
  archive >> hist.histogram;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyEnergyHistogram: Error in binary restart\n"));
  }
#endif

  return archive;
}
