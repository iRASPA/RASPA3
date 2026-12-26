module;

module property_partial_molar_properties;

import std;

import archive;
import stringutils;
import component;
import units;
import averages;
import json;
import property_block_average;

std::string PropertyPartialMolarProperties::writeAveragesStatistics(std::vector<std::size_t> &swappableComponents,
                                                                    std::vector<Component> &components) const
{
  std::ostringstream stream;

  // Conversion from simulation volume units (Angstrom^3 per molecule) to cm^3/mol.
  const double volumeToCm3PerMol = Units::VolumeConversionFactor * Units::AvogadroConstant * 1.0e6;
  // (in reduced units there is no kelvin, joule, mole or centimetre)
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;

  std::print(stream, "Partial molar properties\n");
  std::print(stream, "========================================================================================================================\n\n");

  if (swappableComponents.empty())
  {
    std::print(stream, "No fluctuating components present.\n\n");
  }
  else
  {
    std::pair<PartialMolarPropertiesData, PartialMolarPropertiesData> properties = average();
    for (std::size_t k = 0; k < swappableComponents.size(); k++)
    {
      std::size_t index = swappableComponents[k];
      std::print(stream, "Component {} [{}]\n", index, components[index].name);
      std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");

      // the potential energy is sampled (no ideal-gas thermal energy), and its fluctuation with N is the derivative
      // at constant volume where the volume is fixed, at constant pressure where it fluctuates
      std::print(stream, "  Partial molar potential energy (dU_pot/dN at constant T and {}):\n", variableVolume ? "P" : "V");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        PartialMolarPropertiesData average = averaged(i);
        if (!average.defined)
        {
          std::print(stream, "    Block[ {:2d}] undefined (singular particle-number covariance)\n", i);
          continue;
        }
        std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, Units::EnergyToKelvin * average.partialMolarEnergy[k]);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      if (!properties.first.defined)
      {
        std::print(stream, "    Partial molar energy:   undefined (no block with a defined value)\n");
      }
      else
      {
        std::print(stream, "    Partial molar energy:   {: .6e} +/- {: .6e} [{}]\n",
                   Units::EnergyToKelvin * properties.first.partialMolarEnergy[k],
                   Units::EnergyToKelvin * properties.second.partialMolarEnergy[k],
                   reduced ? Units::unitOfEnergyString : "K");
        if (!reduced)
        {
          std::print(stream, "                            {: .6e} +/- {: .6e} [kJ/mol]\n",
                     Units::EnergyToKJPerMol * properties.first.partialMolarEnergy[k],
                     Units::EnergyToKJPerMol * properties.second.partialMolarEnergy[k]);
        }
      }

      std::print(stream, "  Partial molar volume (dV/dN at constant T and P):\n");
      if (!variableVolume)
      {
        // a fixed volume does not fluctuate with N: the covariance was the rounding of the volume
        std::print(stream, "    undefined (the volume is fixed in this ensemble)\n\n");
        continue;
      }
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        PartialMolarPropertiesData average = averaged(i);
        if (!average.defined)
        {
          std::print(stream, "    Block[ {:2d}] undefined (singular particle-number covariance)\n", i);
          continue;
        }
        std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, average.partialMolarVolume[k]);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      if (!properties.first.defined)
      {
        std::print(stream, "    Partial molar volume:   undefined (no block with a defined value)\n");
      }
      else
      {
        std::print(stream, "    Partial molar volume:   {: .6e} +/- {: .6e} [{}]\n",
                   properties.first.partialMolarVolume[k], properties.second.partialMolarVolume[k],
                   reduced ? Units::unitOfVolumeString : "A^3");
        if (!reduced)
        {
          std::print(stream, "                            {: .6e} +/- {: .6e} [cm^3/mol]\n",
                     volumeToCm3PerMol * properties.first.partialMolarVolume[k],
                     volumeToCm3PerMol * properties.second.partialMolarVolume[k]);
        }
      }
      std::print(stream, "\n");
    }
  }

  std::print(stream, "\n");

  return stream.str();
}

nlohmann::json PropertyPartialMolarProperties::jsonAveragesStatistics(std::vector<std::size_t> &swappableComponents,
                                                                      std::vector<Component> &components) const
{
  nlohmann::json status;

  const double volumeToCm3PerMol = Units::VolumeConversionFactor * Units::AvogadroConstant * 1.0e6;

  // (in reduced units there is no kelvin, joule, mole or centimetre)
  using UnitList = std::vector<std::pair<double, std::string>>;
  const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
  UnitList energyUnits = Units::reportedEnergyUnits();
  for (auto& [factor, unit] : energyUnits) unit = std::format("[{}]", unit);
  const UnitList volumeUnits = reduced ? UnitList{{1.0, std::format("[{}]", Units::unitOfVolumeString)}}
                                       : UnitList{{1.0, "[A^3]"}, {volumeToCm3PerMol, "[cm^3/mol]"}};

  if (!swappableComponents.empty())
  {
    std::pair<PartialMolarPropertiesData, PartialMolarPropertiesData> properties = average();
    for (std::size_t k = 0; k < swappableComponents.size(); k++)
    {
      std::size_t index = swappableComponents[k];

      // an undefined block (singular particle-number covariance) is null, not a number from the failed inverse
      nlohmann::json blockEnergy = nlohmann::json::array();
      nlohmann::json blockVolume = nlohmann::json::array();
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        PartialMolarPropertiesData average = averaged(i);
        if (average.defined)
        {
          blockEnergy.push_back(Units::EnergyToKelvin * average.partialMolarEnergy[k]);
          blockVolume.push_back(average.partialMolarVolume[k]);
        }
        else
        {
          blockEnergy.push_back(nullptr);
          blockVolume.push_back(nullptr);
        }
      }

      status[components[index].name]["partialMolarEnergy"]["block"] = blockEnergy;
      for (const auto& [factor, unit] : energyUnits)
      {
        status[components[index].name]["partialMolarEnergy"]["mean"][unit] =
            factor * properties.first.partialMolarEnergy[k];
        status[components[index].name]["partialMolarEnergy"]["confidence"][unit] =
            factor * properties.second.partialMolarEnergy[k];
      }

      status[components[index].name]["partialMolarEnergy"]["constant"] = variableVolume ? "T,P" : "T,V";
      status[components[index].name]["partialMolarVolume"]["block"] = blockVolume;
      for (const auto& [factor, unit] : volumeUnits)
      {
        status[components[index].name]["partialMolarVolume"]["mean"][unit] =
            factor * properties.first.partialMolarVolume[k];
        status[components[index].name]["partialMolarVolume"]["confidence"][unit] =
            factor * properties.second.partialMolarVolume[k];
      }
      if (!properties.first.defined)
      {
        // no block with defined partial molar properties: null, not the zero the average started from
        for (const char* property : {"partialMolarEnergy", "partialMolarVolume"})
        {
          status[components[index].name][property]["mean"] = nullptr;
          status[components[index].name][property]["confidence"] = nullptr;
        }
      }
      if (!variableVolume)
      {
        // a fixed volume: no partial molar volume
        status[components[index].name]["partialMolarVolume"] = nullptr;
      }
    }
  }

  return status;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PartialMolarPropertiesData &p)
{
  archive << p.size;
  archive << p.partialMolarEnergy;
  archive << p.partialMolarVolume;
  archive << p.defined;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PartialMolarPropertiesData &p)
{
  archive >> p.size;
  archive >> p.partialMolarEnergy;
  archive >> p.partialMolarVolume;
  archive >> p.defined;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PartialMolarPropertiesData: Error in binary restart\n"));
  }
#endif

  return archive;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PartialMolarPropertiesTerms &p)
{
  archive << p.size;
  archive << p.swappableComponents;
  archive << p.totalEnergyTimesNumberOfMolecules;
  archive << p.volumeTimesNumberOfMolecules;
  archive << p.numberOfMoleculesSquared;
  archive << p.numberOfMolecules;
  archive << p.totalEnergy;
  archive << p.volume;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PartialMolarPropertiesTerms &p)
{
  archive >> p.size;
  archive >> p.swappableComponents;
  archive >> p.totalEnergyTimesNumberOfMolecules;
  archive >> p.volumeTimesNumberOfMolecules;
  archive >> p.numberOfMoleculesSquared;
  archive >> p.numberOfMolecules;
  archive >> p.totalEnergy;
  archive >> p.volume;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PartialMolarPropertiesTerms: Error in binary restart\n"));
  }
#endif

  return archive;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyPartialMolarProperties &p)
{
  archive << static_cast<const BlockAverage<PartialMolarPropertiesTerms> &>(p);
  archive << p.variableVolume;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyPartialMolarProperties &p)
{
  archive >> static_cast<BlockAverage<PartialMolarPropertiesTerms> &>(p);
  archive >> p.variableVolume;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyPartialMolarProperties: Error in binary restart\n"));
  }
#endif

  return archive;
}
