module;

module property_temperature;

import std;

import archive;
import units;
import stringutils;

std::string PropertyTemperature::writeAveragesStatistics(const std::string tag)
{
  std::ostringstream stream;
  double conv = Units::TemperatureConversionFactor;

  std::pair<double, double> temperatureAverages = average();
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    double blockAverage = averaged(i);
    std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, conv * blockAverage);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  // (the unit of the unit system: it said K for a run in reduced units as well)
  std::print(stream, "    {} temperature  {: .6e} +/- {: .6e} [{}]\n", tag, conv * temperatureAverages.first,
             conv * temperatureAverages.second, Units::unitOfTemperatureString);
  std::print(stream, "\n");

  return stream.str();
}
