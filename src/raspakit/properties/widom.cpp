module;

module property_widom;

import archive;
import int3;
import units;
import averages;
import stringutils;
import json;

std::vector<HenryCoefficientUnit> henryCoefficientUnits(double temperature, double frameworkMass,
                                                        std::optional<int3> numberOfUnitCells)
{
  const double cells = numberOfUnitCells.transform([](const int3& n) { return static_cast<double>(n.x * n.y * n.z); })
                           .value_or(1.0);
  std::vector<HenryCoefficientUnit> units;
  if (Units::unitSystem == Units::System::ReducedUnits)
  {
    const double beta = 1.0 / (Units::KB * temperature);
    units.push_back({beta / frameworkMass, std::format("molec./{}/({})", Units::unitOfMassString,
                                                       Units::unitOfPressureString)});
    if (numberOfUnitCells) units.push_back({beta / cells, std::format("molec./uc/({})", Units::unitOfPressureString)});
    return units;
  }

  const double cubicMeter = Units::LengthUnit * Units::LengthUnit * Units::LengthUnit;
  const double thermal = Units::MolarGasConstant * temperature;
  const double frameworkDensity = 1e-3 * frameworkMass / (cubicMeter * Units::AvogadroConstant);
  units.push_back({1.0 / (thermal * frameworkDensity), "mol/kg/Pa"});
  if (numberOfUnitCells) units.push_back({Units::AvogadroConstant * cubicMeter / (thermal * cells), "molec./uc/Pa"});
  return units;
}

std::string PropertyWidom::writeAveragesRosenbluthWeightStatistics(double temperature, double volume,
                                                                   std::optional<double> frameworkMass,
                                                                   std::optional<int3> number_of_unit_cells) const
{
  std::ostringstream stream;

  std::pair<double, double> average_rosenbluth_weight = result();

  std::print(stream, "    Widom insertion Rosenbluth weight statistics:\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    double blockAverage = averagedRosenbluthWeight(blockIndex);
    std::print(stream, "        Block[ {:2d}] {: .6e}\n", blockIndex, blockAverage);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    Average Rosenbluth weight:   {: .6e} +/- {: .6e} [-]\n", 
      average_rosenbluth_weight.first, average_rosenbluth_weight.second);
  std::print(stream, "\n\n");

  if (frameworkMass.has_value())
  {
    // K_H = beta <V W> per framework mass (or unit cell): the volume inside the average, not the volume of
    // the last box times <W> (a breathing host that ended closed reported half of it). The conversion
    // factors below are per unit volume.
    const std::pair<double, double> average_volume_weight = henryVolumeWeightResult(volume);
    const std::vector<HenryCoefficientUnit> units =
        henryCoefficientUnits(temperature, frameworkMass.value(), number_of_unit_cells);

    std::print(stream, "    Henry coefficient based on Rosenbluth weight:\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      double blockAverage = units.front().factor * henryVolumeWeight(blockIndex, volume);
      std::print(stream, "        Block[ {:2d}] {: .6e}\n", blockIndex, blockAverage);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (const auto& [factor, unit] : units)
    {
      std::print(stream, "    Average Henry coefficient:   {: .6e} +/- {: .6e} [{}]\n",
                 average_volume_weight.first * factor, average_volume_weight.second * factor, unit);
    }
    std::print(stream, "\n\n");
  }

  return stream.str();
}

std::string PropertyWidom::writeAveragesChemicalPotentialStatistics(double beta,
                                                                    std::optional<double> imposedChemicalPotential,
                                                                    std::optional<double> imposedFugacity) const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;

  std::pair<WidomData, WidomData> average_chemical_potential = chemicalPotentialResult(beta);
  std::pair<double, double> average_fugacity = fugacityResult(beta);

  switch (Units::unitSystem)
  {
    case Units::System::RASPA:
    {
      std::print(stream, "    Widom insertion chemical potential statistics:\n");
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        double blockAverage = averagedChemicalPotential(blockIndex, beta).excess;
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, conv * blockAverage);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");

      std::print(stream, "    Excess chemical potential:          {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * average_chemical_potential.first.excess,
                 Units::EnergyToKelvin * average_chemical_potential.second.excess);
      std::print(stream, "    Ideal chemical potential:           {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * average_chemical_potential.first.idealGas,
                 Units::EnergyToKelvin * average_chemical_potential.second.idealGas);
      std::print(stream, "    Total chemical potential:           {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * average_chemical_potential.first.total,
                 Units::EnergyToKelvin * average_chemical_potential.second.total);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:         {: .6e} [K]\n",
                   Units::EnergyToKelvin * imposedChemicalPotential.value());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential:          {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * average_chemical_potential.first.excess,
                 Units::EnergyToKJPerMol * average_chemical_potential.second.excess);
      std::print(stream, "    Ideal chemical potential:           {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * average_chemical_potential.first.idealGas,
                 Units::EnergyToKJPerMol * average_chemical_potential.second.idealGas);
      std::print(stream, "    Total chemical potential:           {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * average_chemical_potential.first.total,
                 Units::EnergyToKJPerMol * average_chemical_potential.second.total);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:         {: .6e} [kJ/mol]\n",
                   Units::EnergyToKJPerMol * imposedChemicalPotential.value());
      }
      std::print(stream, "\n");

      std::print(stream, "    Widom insertion fugacity statistics:\n");
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        double blockAverage = averagedFugacity(blockIndex, beta);
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, Units::PressureConversionFactor * blockAverage);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Measured fugacity:          {: .6e} +/- {: .6e} [Pa]\n",
                 Units::PressureConversionFactor * average_fugacity.first,
                 Units::PressureConversionFactor * average_fugacity.second);
      if (imposedFugacity)
      {
        std::print(stream, "    Imposed fugacity:         {: .6e} [Pa]\n",
                   Units::PressureConversionFactor * imposedFugacity.value());
      }
    }
    break;
    case Units::System::ReducedUnits:
    {
      std::print(stream, "    Widom insertion chemical potential statistics:\n");
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        double blockAverage = averagedChemicalPotential(blockIndex, beta).excess;
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, beta * blockAverage);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Beta * Excess chemical potential:          {: .6e} +/- {: .6e} [-]\n",
                 beta * average_chemical_potential.first.excess,
                 beta * average_chemical_potential.second.excess);
      std::print(stream, "    Beta * Ideal chemical potential:           {: .6e} +/- {: .6e} [-]\n",
                 beta * average_chemical_potential.first.idealGas,
                 beta * average_chemical_potential.second.idealGas);
      std::print(stream, "    Beta * Total chemical potential:           {: .6e} +/- {: .6e} [-]\n",
                 beta * average_chemical_potential.first.total,
                 beta * average_chemical_potential.second.total);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Beta * Imposed chemical potential:  {: .6e} [-]\n",
                   beta * imposedChemicalPotential.value());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential:          {: .6e} +/- {: .6e} [{}]\n",
                 average_chemical_potential.first.excess, average_chemical_potential.second.excess,
                 Units::unitOfEnergyString);
      std::print(stream, "    Ideal chemical potential:           {: .6e} +/- {: .6e} [{}]\n",
                 average_chemical_potential.first.idealGas, average_chemical_potential.second.idealGas,
                 Units::unitOfEnergyString);
      std::print(stream, "    Total chemical potential:           {: .6e} +/- {: .6e} [{}]\n",
                 average_chemical_potential.first.total, average_chemical_potential.second.total,
                 Units::unitOfEnergyString);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:  {: .6e} [{}]\n", imposedChemicalPotential.value(),
                   Units::unitOfEnergyString);
      }
      std::print(stream, "\n");

      std::print(stream, "    Widom insertion fugacity statistics:\n");
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        double blockAverage = averagedFugacity(blockIndex, beta);
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, Units::PressureConversionFactor * blockAverage);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Total fugacity:           {: .6e} +/- {: .6e} [{}]\n",
                 Units::PressureConversionFactor * average_fugacity.first, 
                 Units::PressureConversionFactor * average_fugacity.second,
                 Units::unitOfPressureString);
      if (imposedFugacity)
      {
        std::print(stream, "    Imposed fugacity:  {: .6e} [{}]\n",
                   Units::PressureConversionFactor * imposedFugacity.value(), Units::unitOfPressureString);
      }
      break;
    }
  }

  std::print(stream, "\n\n");

  return stream.str();
}

std::string PropertyWidom::writeAveragesZeroLoadingHeatOfAdsorptionStatistics(double beta) const
{
  std::ostringstream stream;
  const auto [average, error] = zeroLoadingHeatOfAdsorptionResult(beta);

  std::print(stream, "    Zero-loading heat of adsorption from Widom insertion:\n");
  std::print(stream, "    ---------------------------------------------------------------------------\n");
  if (Units::unitSystem == Units::System::ReducedUnits)
  {
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      std::print(stream, "        Block[ {:2d}] {: .6e} [{}]\n", blockIndex,
                 averagedZeroLoadingHeatOfAdsorption(blockIndex, beta), Units::unitOfEnergyString);
    }
    std::print(stream, "    ---------------------------------------------------------------------------\n");
    std::print(stream, "    Average Qst^0:                   {: .6e} +/- {: .6e} [{}]\n\n\n", average, error,
               Units::unitOfEnergyString);
    return stream.str();
  }
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    const double blockAverage = averagedZeroLoadingHeatOfAdsorption(blockIndex, beta);
    std::print(stream, "        Block[ {:2d}] {: .6e} [K]  {: .6e} [kJ/mol]\n", blockIndex,
               Units::EnergyToKelvin * blockAverage, Units::EnergyToKJPerMol * blockAverage);
  }
  std::print(stream, "    ---------------------------------------------------------------------------\n");
  std::print(stream, "    Average Qst^0:                   {: .6e} +/- {: .6e} [K]\n",
             Units::EnergyToKelvin * average, Units::EnergyToKelvin * error);
  std::print(stream, "    Average Qst^0:                   {: .6e} +/- {: .6e} [kJ/mol]\n\n\n",
             Units::EnergyToKJPerMol * average, Units::EnergyToKJPerMol * error);
  return stream.str();
}

nlohmann::json PropertyWidom::jsonAveragesRosenbluthWeightStatistics(double temperature, double volume,
                                                                     std::optional<double> frameworkMass,
                                                                     std::optional<int3> number_of_unit_cells) const
{
  nlohmann::json status;

  std::pair<double, double> average_rosenbluth_weight = result();

  std::vector<double> blocks(numberOfBlocks);
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    blocks[blockIndex] = averagedRosenbluthWeight(blockIndex);
  }
  status["rosenbluthWeight"]["blocks"]["[-]"] = blocks;
  status["rosenbluthWeight"]["mean"]["[-]"] = average_rosenbluth_weight.first;
  status["rosenbluthWeight"]["confidence"]["[-]"] = average_rosenbluth_weight.second;

  if (frameworkMass.has_value())
  {
    // K_H = beta <V W> per framework mass (or unit cell): the volume inside the average, not the volume of
    // the last box times <W> (a breathing host that ended closed reported half of it). The conversion
    // factors below are per unit volume.
    const std::pair<double, double> average_volume_weight = henryVolumeWeightResult(volume);
    const std::vector<HenryCoefficientUnit> units =
        henryCoefficientUnits(temperature, frameworkMass.value(), number_of_unit_cells);

    std::vector<double> henryBlocks(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      henryBlocks[blockIndex] = units.front().factor * henryVolumeWeight(blockIndex, volume);
    }
    status["henryCoefficient"]["blocks"][std::format("[{}]", units.front().unit)] = henryBlocks;
    for (const auto& [factor, unit] : units)
    {
      status["henryCoefficient"]["mean"][std::format("[{}]", unit)] = average_volume_weight.first * factor;
      status["henryCoefficient"]["confidence"][std::format("[{}]", unit)] = average_volume_weight.second * factor;
    }
  }

  return status;
}

nlohmann::json PropertyWidom::jsonAveragesChemicalPotentialStatistics(double beta,
                                                                      std::optional<double> imposedChemicalPotential,
                                                                      std::optional<double> imposedFugacity) const
{
  nlohmann::json status;

  std::pair<WidomData, WidomData> average_chemical_potential = chemicalPotentialResult(beta);
  std::pair<double, double> average_fugacity = fugacityResult(beta);

  std::vector<double> excessBlocks(numberOfBlocks);
  std::vector<double> fugacityBlocks(numberOfBlocks);
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    excessBlocks[blockIndex] = Units::EnergyToKelvin * averagedChemicalPotential(blockIndex, beta).excess;
    fugacityBlocks[blockIndex] = Units::PressureConversionFactor * averagedFugacity(blockIndex, beta);
  }

  const std::vector<std::pair<double, std::string>> units = Units::reportedEnergyUnits();
  status["excessChemicalPotential"]["blocks"][std::format("[{}]", units.front().second)] = excessBlocks;
  const auto& [mean, confidence] = average_chemical_potential;
  for (const auto& [factor, name] : units)
  {
    const std::string unit = std::format("[{}]", name);
    status["excessChemicalPotential"]["mean"][unit] = factor * mean.excess;
    status["excessChemicalPotential"]["confidence"][unit] = factor * confidence.excess;
    status["idealGasChemicalPotential"]["mean"][unit] = factor * mean.idealGas;
    status["idealGasChemicalPotential"]["confidence"][unit] = factor * confidence.idealGas;
    status["totalChemicalPotential"]["mean"][unit] = factor * mean.total;
    status["totalChemicalPotential"]["confidence"][unit] = factor * confidence.total;
    if (imposedChemicalPotential) status["imposedChemicalPotential"][unit] = factor * imposedChemicalPotential.value();
  }

  status["measuredFugacity"]["blocks"] = fugacityBlocks;
  status["measuredFugacity"]["mean"] = Units::PressureConversionFactor * average_fugacity.first;
  status["measuredFugacity"]["confidence"] = Units::PressureConversionFactor * average_fugacity.second;
  if (imposedFugacity)
  {
    status["imposedFugacity"] = Units::PressureConversionFactor * imposedFugacity.value();
  }

  return status;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyWidom &w)
{
  archive << w.versionNumber;

  archive << w.numberOfBlocks;
  archive << w.rosenbluthWeight;
  archive << w.chemicalPotentialTerms;
  archive << w.volumeRosenbluthWeight;
  archive << w.zeroLoadingHeatTerms;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyWidom &w)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > w.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'PropertyWidom' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> w.numberOfBlocks;
  archive >> w.rosenbluthWeight;
  archive >> w.chemicalPotentialTerms;
  if (versionNumber >= 2)
  {
    archive >> w.volumeRosenbluthWeight;
  }
  else
  {
    w.volumeRosenbluthWeight = BlockAverage<double>(w.numberOfBlocks);
  }
  if (versionNumber >= 3)
    archive >> w.zeroLoadingHeatTerms;
  else
    w.zeroLoadingHeatTerms = BlockAverage<WidomData>(w.numberOfBlocks);

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyWidom: Error in binary restart\n"));
  }
#endif

  return archive;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const WidomData &l)
{
  archive << l.versionNumber;

  archive << l.total;
  archive << l.excess;
  archive << l.idealGas;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, WidomData &l)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > l.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'WidomData' at line {} in file {}\n", location.line(),
                                         location.file_name()));
  }

  archive >> l.total;
  archive >> l.excess;
  archive >> l.idealGas;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("WidomData: Error in binary restart\n"));
  }
#endif

  return archive;
}
