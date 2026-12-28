module;

module property_energy;

import std;

import archive;
import stringutils;
import framework;
import component;
import energy_dudlambda;
import energy_status;
import energy_status_intra;
import energy_status_inter;
import averages;
import units;
import json;

std::string PropertyEnergy::writeAveragesStatistics(bool externalField, std::optional<Framework> &framework,
                                                    std::vector<Component> &components, bool useMBX) const
{
  std::ostringstream stream;

  std::pair<EnergyStatus, EnergyStatus> computedAverage = average();

  std::print(stream, "Energy averages and statistics:\n");
  std::print(stream, "========================================================================================================================\n\n");

  if (externalField)
  {
    std::print(stream, "ExternalField-molecular energy:\n");
    std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

    for (std::size_t k = 0; k < 1; k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    ExternalField-molecule energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, "external field", components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.externalFieldComponentEnergy(k, l).totalInter.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.externalFieldComponentEnergy(k, l).totalInter.energy,
                   prefactor * computedAverage.second.externalFieldComponentEnergy(k, l).totalInter.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }
    std::print(stream, "\n\n");

    std::print(stream, "ExternalField-molecule energy contributions per energy type:\n");
    std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

    for (std::size_t k = 0; k < 1; k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Van der Waals energy{} {}-{} [{}-{}]:\n", Units::displayedUnitOfEnergyConversionString,
                   k, l, "external field", components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.externalFieldComponentEnergy(k, l).VanDerWaals.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.externalFieldComponentEnergy(k, l).VanDerWaals.energy,
                   prefactor * computedAverage.second.externalFieldComponentEnergy(k, l).VanDerWaals.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < 1; k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    VDW Tail-Correction energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, "external field", components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.externalFieldComponentEnergy(k, l).VanDerWaalsTailCorrection.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(
            stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
            prefactor * computedAverage.first.externalFieldComponentEnergy(k, l).VanDerWaalsTailCorrection.energy,
            prefactor * computedAverage.second.externalFieldComponentEnergy(k, l).VanDerWaalsTailCorrection.energy,
            Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < 1; k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Coulomb Real energy{} {}-{} [{}-{}]:\n", Units::displayedUnitOfEnergyConversionString,
                   k, l, "external field", components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.externalFieldComponentEnergy(k, l).CoulombicReal.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.externalFieldComponentEnergy(k, l).CoulombicReal.energy,
                   prefactor * computedAverage.second.externalFieldComponentEnergy(k, l).CoulombicReal.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < 1; k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Coulomb Fourier energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, "external field", components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.externalFieldComponentEnergy(k, l).CoulombicFourier.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.externalFieldComponentEnergy(k, l).CoulombicFourier.energy,
                   prefactor * computedAverage.second.externalFieldComponentEnergy(k, l).CoulombicFourier.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }
    std::print(stream, "\n\n");
  }

  if (framework.has_value())
  {
    std::print(stream, "Framework-molecule energy:\n");
    std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

    for (std::size_t k = 0; k < framework->numberOfComponents; k++)
    {
      for (std::size_t l = 0; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Framework-molecule energy{} {}-{} [{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.frameworkComponentEnergy(k, l).totalInter.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.frameworkComponentEnergy(k, l).totalInter.energy,
                   prefactor * computedAverage.second.frameworkComponentEnergy(k, l).totalInter.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }
    std::print(stream, "\n\n");

    std::print(stream, "Framework-molecule energy contributions per energy type:\n");
    std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

    for (std::size_t k = 0; k < framework->numberOfComponents; k++)
    {
      for (std::size_t l = 0; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Van der Waals energy{} {}-{} [{}]:\n", Units::displayedUnitOfEnergyConversionString, k,
                   l, components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.frameworkComponentEnergy(k, l).VanDerWaals.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.frameworkComponentEnergy(k, l).VanDerWaals.energy,
                   prefactor * computedAverage.second.frameworkComponentEnergy(k, l).VanDerWaals.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < framework->numberOfComponents; k++)
    {
      for (std::size_t l = 0; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    VDW Tail-Correction energy{} {}-{} [{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.frameworkComponentEnergy(k, l).VanDerWaalsTailCorrection.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.frameworkComponentEnergy(k, l).VanDerWaalsTailCorrection.energy,
                   prefactor * computedAverage.second.frameworkComponentEnergy(k, l).VanDerWaalsTailCorrection.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < framework->numberOfComponents; k++)
    {
      for (std::size_t l = 0; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Coulomb Real energy{} {}-{} [{}]:\n", Units::displayedUnitOfEnergyConversionString, k,
                   l, components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.frameworkComponentEnergy(k, l).CoulombicReal.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.frameworkComponentEnergy(k, l).CoulombicReal.energy,
                   prefactor * computedAverage.second.frameworkComponentEnergy(k, l).CoulombicReal.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }

    for (std::size_t k = 0; k < framework->numberOfComponents; k++)
    {
      for (std::size_t l = 0; l < components.size(); l++)
      {
        double prefactor = Units::EnergyToKelvin;
        std::print(stream, "    Coulomb Fourier energy{} {}-{} [{}]:\n", Units::displayedUnitOfEnergyConversionString,
                   k, l, components[l].name);
        std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
        for (std::size_t i = 0; i < numberOfBlocks; ++i)
        {
          EnergyStatus blockAverage = averaged(i);
          std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                     prefactor * blockAverage.frameworkComponentEnergy(k, l).CoulombicFourier.energy);
        }
        std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                   prefactor * computedAverage.first.frameworkComponentEnergy(k, l).CoulombicFourier.energy,
                   prefactor * computedAverage.second.frameworkComponentEnergy(k, l).CoulombicFourier.energy,
                   Units::displayedUnitOfEnergyString);
        std::print(stream, "\n");
      }
    }
    std::print(stream, "\n\n");
  }

  std::print(stream, "Inter-molecular energy:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

  for (std::size_t k = 0; k < components.size(); k++)
  {
    for (std::size_t l = k; l < components.size(); l++)
    {
      double prefactor = Units::EnergyToKelvin;
      if (k == l)
      {
        std::print(stream, "    Inter-molecular energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, components[k].name, components[l].name);
      }
      else
      {
        prefactor *= 2.0;
        std::print(stream, "    Inter-molecular energy{} {}-{} + {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, l, k, components[k].name, components[l].name);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.componentEnergy(k, l).totalInter.energy);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.componentEnergy(k, l).totalInter.energy,
                 prefactor * computedAverage.second.componentEnergy(k, l).totalInter.energy,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }
  std::print(stream, "\n\n");

  std::print(stream, "Inter-molecular energy contributions per energy type:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

  // Write Van der Waals intermolecular energy
  for (std::size_t k = 0; k < components.size(); k++)
  {
    for (std::size_t l = k; l < components.size(); l++)
    {
      double prefactor = Units::EnergyToKelvin;
      if (k == l)
      {
        std::print(stream, "    Van der Waals energy{} {}-{} [{}-{}]:\n", Units::displayedUnitOfEnergyConversionString,
                   k, l, components[k].name, components[l].name);
      }
      else
      {
        prefactor *= 2.0;
        std::print(stream, "    Van der Waals energy{} {}-{} + {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, l, k, components[k].name, components[l].name);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.componentEnergy(k, l).VanDerWaals.energy);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.componentEnergy(k, l).VanDerWaals.energy,
                 prefactor * computedAverage.second.componentEnergy(k, l).VanDerWaals.energy,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }

  for (std::size_t k = 0; k < components.size(); k++)
  {
    for (std::size_t l = k; l < components.size(); l++)
    {
      double prefactor = Units::EnergyToKelvin;
      if (k == l)
      {
        std::print(stream, "    VDW Tail-Correction energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, components[k].name, components[l].name);
      }
      else
      {
        prefactor *= 2.0;
        std::print(stream, "    VDW Tail-Correction energy{} {}-{} + {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, l, k, components[k].name, components[l].name);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.componentEnergy(k, l).VanDerWaalsTailCorrection.energy);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.componentEnergy(k, l).VanDerWaalsTailCorrection.energy,
                 prefactor * computedAverage.second.componentEnergy(k, l).VanDerWaalsTailCorrection.energy,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }

  for (std::size_t k = 0; k < components.size(); k++)
  {
    for (std::size_t l = k; l < components.size(); l++)
    {
      double prefactor = Units::EnergyToKelvin;
      if (k == l)
      {
        std::print(stream, "    Coulomb Real energy{} {}-{} [{}-{}]:\n", Units::displayedUnitOfEnergyConversionString,
                   k, l, components[k].name, components[l].name);
      }
      else
      {
        prefactor *= 2.0;
        std::print(stream, "    Coulomb Real energy{} {}-{} + {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, l, k, components[k].name, components[l].name);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.componentEnergy(k, l).CoulombicReal.energy);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.componentEnergy(k, l).CoulombicReal.energy,
                 prefactor * computedAverage.second.componentEnergy(k, l).CoulombicReal.energy,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }

  for (std::size_t k = 0; k < components.size(); k++)
  {
    for (std::size_t l = k; l < components.size(); l++)
    {
      double prefactor = Units::EnergyToKelvin;
      if (k == l)
      {
        std::print(stream, "    Coulomb Fourier energy{} {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, components[k].name, components[l].name);
      }
      else
      {
        prefactor *= 2.0;
        std::print(stream, "    Coulomb Fourier energy{} {}-{} + {}-{} [{}-{}]:\n",
                   Units::displayedUnitOfEnergyConversionString, k, l, l, k, components[k].name, components[l].name);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.componentEnergy(k, l).CoulombicFourier.energy);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.componentEnergy(k, l).CoulombicFourier.energy,
                 prefactor * computedAverage.second.componentEnergy(k, l).CoulombicFourier.energy,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }

  std::print(stream, "Intra-molecular energies per energy type:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");

  for (std::size_t k = 0; k < components.size(); k++)
  {
    if (!components[k].intraMolecularPotentials.bonds.empty())
    {
      std::print(stream, "    Bond energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bond);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bond,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bond, Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.ureyBradleys.empty())
    {
      std::print(stream, "    Urey-Bradley energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].ureyBradley);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].ureyBradley,
                 prefactor * computedAverage.second.intraComponentEnergies[k].ureyBradley,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bends.empty())
    {
      std::print(stream, "    Bend energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bend);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bend,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bend, Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.inversionBends.empty())
    {
      std::print(stream, "    Inversion-bend energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].inversionBend);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].inversionBend,
                 prefactor * computedAverage.second.intraComponentEnergies[k].inversionBend,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.outOfPlaneBends.empty())
    {
      std::print(stream, "    Out-of-plane bend energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].outOfPlaneBend);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].outOfPlaneBend,
                 prefactor * computedAverage.second.intraComponentEnergies[k].outOfPlaneBend,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.torsions.empty())
    {
      std::print(stream, "    Torsion energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].torsion);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].torsion,
                 prefactor * computedAverage.second.intraComponentEnergies[k].torsion,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.improperTorsions.empty())
    {
      std::print(stream, "    Improper torsion energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].improperTorsion);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].improperTorsion,
                 prefactor * computedAverage.second.intraComponentEnergies[k].improperTorsion,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bondBonds.empty())
    {
      std::print(stream, "    Bond-bond energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bondBond);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bondBond,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bondBond,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bondBends.empty())
    {
      std::print(stream, "    Bond-bend energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bondBend);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bondBend,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bondBend,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bondTorsions.empty())
    {
      std::print(stream, "    Bond-torsion energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bondTorsion);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bondTorsion,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bondTorsion,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bendBends.empty())
    {
      std::print(stream, "    Bend-bend energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bendBend);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bendBend,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bendBend,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.bendTorsions.empty())
    {
      std::print(stream, "    Bend-Torsion energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].bendTorsion);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].bendTorsion,
                 prefactor * computedAverage.second.intraComponentEnergies[k].bendTorsion,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (!components[k].intraMolecularPotentials.cmaps.empty())
    {
      std::print(stream, "    CMAP energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].cmap);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].cmap,
                 prefactor * computedAverage.second.intraComponentEnergies[k].cmap,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (components[k].intraMolecularPotentials.numberOfVanDerWaalsPairs() > 0)
    {
      std::print(stream, "    Intra Van Der Waals energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].vanDerWaals);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].vanDerWaals,
                 prefactor * computedAverage.second.intraComponentEnergies[k].vanDerWaals,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }

    if (components[k].intraMolecularPotentials.numberOfCoulombPairs() > 0)
    {
      std::print(stream, "    Intra Coulomb energy{} {} [{}]\n", Units::displayedUnitOfEnergyConversionString, k,
                 components[k].name);
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      double prefactor = Units::EnergyToKelvin;
      for (std::size_t i = 0; i < numberOfBlocks; ++i)
      {
        EnergyStatus blockAverage = averaged(i);
        std::print(stream, "        Block[ {:2d}] {: .6e}\n", i,
                   prefactor * blockAverage.intraComponentEnergies[k].coulomb);
      }
      std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
                 prefactor * computedAverage.first.intraComponentEnergies[k].coulomb,
                 prefactor * computedAverage.second.intraComponentEnergies[k].coulomb,
                 Units::displayedUnitOfEnergyString);
      std::print(stream, "\n");
    }
  }
  std::print(stream, "\n");

  double prefactor = Units::EnergyToKelvin;

  // The system selects the model; accumulator metadata can remain false, including in saved restarts.
  if (useMBX)
  {
    std::print(stream, "MBX:\n");
    std::print(stream, "-------------------------------------------------------------------------------\n\n");
    std::print(stream, "    MBX energy{}\n", Units::displayedUnitOfEnergyConversionString);
    std::print(stream, "    ---------------------------------------------------------------------------\n");
    for (std::size_t i = 0; i < numberOfBlocks; ++i)
    {
      EnergyStatus blockAverage = averaged(i);
      std::print(stream, "        Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.mbxEnergy.energy);
    }
    std::print(stream, "        -----------------------------------------------------------------------\n");
    std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
               prefactor * computedAverage.first.mbxEnergy.energy, prefactor * computedAverage.second.mbxEnergy.energy,
               Units::displayedUnitOfEnergyString);
    std::print(stream, "\n");
  }

  if (computedAverage.first.phastMBD.energy != 0.0 || computedAverage.second.phastMBD.energy != 0.0)
  {
    std::print(stream, "PHAST-MBD correction:\n");
    std::print(stream, "-------------------------------------------------------------------------------\n\n");
    std::print(stream, "    PHAST-MBD correction energy{}\n", Units::displayedUnitOfEnergyConversionString);
    std::print(stream, "    ---------------------------------------------------------------------------\n");
    for (std::size_t i = 0; i < numberOfBlocks; ++i)
    {
      EnergyStatus blockAverage = averaged(i);
      std::print(stream, "        Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.phastMBD.energy);
    }
    std::print(stream, "        -----------------------------------------------------------------------\n");
    std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
               prefactor * computedAverage.first.phastMBD.energy, prefactor * computedAverage.second.phastMBD.energy,
               Units::displayedUnitOfEnergyString);
    std::print(stream, "\n");
  }

  std::print(stream, "Kinetic Energies:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n\n");
  std::print(stream, "    Translational Kinetic energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "        Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.translationalKineticEnergy);
  }
  std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
             prefactor * computedAverage.first.translationalKineticEnergy,
             prefactor * computedAverage.second.translationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  std::print(stream, "    Rotational Kinetic energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "        Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.rotationalKineticEnergy);
  }
  std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n",
             prefactor * computedAverage.first.rotationalKineticEnergy,
             prefactor * computedAverage.second.rotationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  std::print(stream, "    Nose Hoover energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "        Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.noseHooverEnergy);
  }
  std::print(stream, "        ----------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "        Average  {: .6e} +/- {: .6e} [{}]\n", prefactor * computedAverage.first.noseHooverEnergy,
             prefactor * computedAverage.second.noseHooverEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  std::print(stream, "Polarization energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.polarizationEnergy.energy);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    Average  {: .6e} +/- {: .6e} [{}]\n",
             prefactor * computedAverage.first.polarizationEnergy.energy,
             prefactor * computedAverage.second.polarizationEnergy.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  for (std::size_t k = 0; k < components.size(); ++k)
  {
    auto& mean = computedAverage.first;
    auto& error = computedAverage.second;
    if (mean.componentEnergy(k, k).directPolarizationTotal == 0.0) continue;
    std::print(stream, "    Direct polarization on {}  {: .6e} +/- {: .6e} [{}]\n", components[k].name,
               prefactor * mean.componentEnergy(k, k).directPolarizationTotal,
               prefactor * error.componentEnergy(k, k).directPolarizationTotal, Units::displayedUnitOfEnergyString);
    if (framework)
      std::print(stream, "      from framework  {: .6e} +/- {: .6e}\n",
                 prefactor * mean.frameworkComponentEnergy(0, k).directPolarization,
                 prefactor * error.frameworkComponentEnergy(0, k).directPolarization);
    for (std::size_t l = 0; l < components.size(); ++l)
      std::print(stream, "      from {}  {: .6e} +/- {: .6e}\n", components[l].name,
                 prefactor * mean.componentEnergy(k, l).directPolarization,
                 prefactor * error.componentEnergy(k, l).directPolarization);
  }
  std::print(stream, "Cross-link energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.crossLinkEnergy.energy);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    Average  {: .6e} +/- {: .6e} [{}]\n",
             prefactor * computedAverage.first.crossLinkEnergy.energy,
             prefactor * computedAverage.second.crossLinkEnergy.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  std::print(stream, "Framework energy (mobile atoms){}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.frameworkEnergy.energy);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    Average  {: .6e} +/- {: .6e} [{}]\n",
             prefactor * computedAverage.first.frameworkEnergy.energy,
             prefactor * computedAverage.second.frameworkEnergy.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  std::print(stream, "Total energy{}\n", Units::displayedUnitOfEnergyConversionString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfBlocks; ++i)
  {
    EnergyStatus blockAverage = averaged(i);
    std::print(stream, "    Block[ {:2d}] {: .6e}\n", i, prefactor * blockAverage.totalEnergy.energy);
  }
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    Average  {: .6e} +/- {: .6e} [{}]\n", prefactor * computedAverage.first.totalEnergy.energy,
             prefactor * computedAverage.second.totalEnergy.energy, Units::displayedUnitOfEnergyString);

  std::print(stream, "\n");

  return stream.str();
}

nlohmann::json PropertyEnergy::jsonAveragesStatistics(bool externalField, std::optional<Framework> &framework,
                                                      std::vector<Component> &components) const
{
  nlohmann::json status;

  std::pair<EnergyStatus, EnergyStatus> computedAverage = average();
  std::vector<EnergyStatus> blockEnergies = blockEnergy();

  for (std::size_t k = 0; k < components.size(); k++)
  {
    if (externalField)
    {
      std::size_t l = 0;
      std::string pair = std::format("{}", components[k].name);
      double prefactor = Units::EnergyToKelvin;

      std::vector<double> tmp(numberOfBlocks);
      std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                     { return prefactor * block.externalFieldComponentEnergy(l, k).totalInter.energy; });
      status["ExternalField-Molecule"][pair]["total"]["block"] = tmp;
      status["ExternalField-Molecule"][pair]["total"]["mean"] =
          prefactor * computedAverage.first.externalFieldComponentEnergy(l, k).totalInter.energy;
      status["ExternalField-Molecule"][pair]["total"]["confidence"] =
          prefactor * computedAverage.second.externalFieldComponentEnergy(l, k).totalInter.energy;

      std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                     { return prefactor * block.externalFieldComponentEnergy(l, k).VanDerWaals.energy; });
      status["ExternalField-Molecule"][pair]["vanDerWaals"]["block"] = tmp;
      status["ExternalField-Molecule"][pair]["vanDerWaals"]["mean"] =
          prefactor * computedAverage.first.externalFieldComponentEnergy(l, k).VanDerWaals.energy;
      status["ExternalField-Molecule"][pair]["vanDerWaals"]["confidence"] =
          prefactor * computedAverage.second.externalFieldComponentEnergy(l, k).VanDerWaals.energy;

      std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                     { return prefactor * block.externalFieldComponentEnergy(l, k).VanDerWaalsTailCorrection.energy; });
      status["ExternalField-Molecule"][pair]["tailCorrection"]["block"] = tmp;
      status["ExternalField-Molecule"][pair]["tailCorrection"]["mean"] =
          prefactor * computedAverage.first.externalFieldComponentEnergy(l, k).VanDerWaalsTailCorrection.energy;
      status["ExternalField-Molecule"][pair]["tailCorrection"]["confidence"] =
          prefactor * computedAverage.second.externalFieldComponentEnergy(l, k).VanDerWaalsTailCorrection.energy;

      std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                     { return prefactor * block.externalFieldComponentEnergy(l, k).CoulombicReal.energy; });
      status["ExternalField-Molecule"][pair]["coulombReal"]["block"] = tmp;
      status["ExternalField-Molecule"][pair]["coulombReal"]["mean"] =
          prefactor * computedAverage.first.externalFieldComponentEnergy(l, k).CoulombicReal.energy;
      status["ExternalField-Molecule"][pair]["coulombReal"]["confidence"] =
          prefactor * computedAverage.second.externalFieldComponentEnergy(l, k).CoulombicReal.energy;

      std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                     { return prefactor * block.externalFieldComponentEnergy(l, k).CoulombicFourier.energy; });
      status["ExternalField-Molecule"][pair]["coulombFourier"]["block"] = tmp;
      status["ExternalField-Molecule"][pair]["coulombFourier"]["mean"] =
          prefactor * computedAverage.first.externalFieldComponentEnergy(l, k).CoulombicFourier.energy;
      status["ExternalField-Molecule"][pair]["coulombFourier"]["confidence"] =
          prefactor * computedAverage.second.externalFieldComponentEnergy(l, k).CoulombicFourier.energy;
    }

    if (framework.has_value())
    {
      for (std::size_t l = 0; l < framework->numberOfComponents; l++)
      {
        double prefactor = Units::EnergyToKelvin;
        // one entry per framework part: a framework of several parts keys them apart
        std::string pair = framework->numberOfComponents > 1 ? std::format("{}-{}", l, components[k].name)
                                                             : std::format("{}", components[k].name);
        std::vector<double> tmp(numberOfBlocks);

        std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                       { return prefactor * block.frameworkComponentEnergy(l, k).totalInter.energy; });
        status["Framework-Molecule"][pair]["total"]["block"] = tmp;
        status["Framework-Molecule"][pair]["total"]["mean"] =
            prefactor * computedAverage.first.frameworkComponentEnergy(l, k).totalInter.energy;
        status["Framework-Molecule"][pair]["total"]["confidence"] =
            prefactor * computedAverage.second.frameworkComponentEnergy(l, k).totalInter.energy;

        std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                       { return prefactor * block.frameworkComponentEnergy(l, k).VanDerWaals.energy; });
        status["Framework-Molecule"][pair]["vanDerWaals"]["block"] = tmp;
        status["Framework-Molecule"][pair]["vanDerWaals"]["mean"] =
            prefactor * computedAverage.first.frameworkComponentEnergy(l, k).VanDerWaals.energy;
        status["Framework-Molecule"][pair]["vanDerWaals"]["confidence"] =
            prefactor * computedAverage.second.frameworkComponentEnergy(l, k).VanDerWaals.energy;

        std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                       { return prefactor * block.frameworkComponentEnergy(l, k).VanDerWaalsTailCorrection.energy; });
        status["Framework-Molecule"][pair]["tailCorrection"]["block"] = tmp;
        status["Framework-Molecule"][pair]["tailCorrection"]["mean"] =
            prefactor * computedAverage.first.frameworkComponentEnergy(l, k).VanDerWaalsTailCorrection.energy;
        status["Framework-Molecule"][pair]["tailCorrection"]["confidence"] =
            prefactor * computedAverage.second.frameworkComponentEnergy(l, k).VanDerWaalsTailCorrection.energy;

        std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                       { return prefactor * block.frameworkComponentEnergy(l, k).CoulombicReal.energy; });
        status["Framework-Molecule"][pair]["coulombReal"]["block"] = tmp;
        status["Framework-Molecule"][pair]["coulombReal"]["mean"] =
            prefactor * computedAverage.first.frameworkComponentEnergy(l, k).CoulombicReal.energy;
        status["Framework-Molecule"][pair]["coulombReal"]["confidence"] =
            prefactor * computedAverage.second.frameworkComponentEnergy(l, k).CoulombicReal.energy;

        std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(), [prefactor, k, l](EnergyStatus &block)
                       { return prefactor * block.frameworkComponentEnergy(l, k).CoulombicFourier.energy; });
        status["Framework-Molecule"][pair]["coulombFourier"]["block"] = tmp;
        status["Framework-Molecule"][pair]["coulombFourier"]["mean"] =
            prefactor * computedAverage.first.frameworkComponentEnergy(l, k).CoulombicFourier.energy;
        status["Framework-Molecule"][pair]["coulombFourier"]["confidence"] =
            prefactor * computedAverage.second.frameworkComponentEnergy(l, k).CoulombicFourier.energy;
      }
    }
  }

  // The terms the text report prints and this did not: the energies between the molecules, those inside them, the
  // kinetic energies, and the polarization, cross-link and mobile-framework energies. A reader of the JSON had the
  // framework-molecule terms and the total, and no way to the rest.
  {
    const double toKelvin = Units::EnergyToKelvin;
    const auto put = [&](nlohmann::json &entry, double factor, auto &&valueOf)
    {
      std::vector<double> blocks(numberOfBlocks);
      std::transform(blockEnergies.begin(), blockEnergies.end(), blocks.begin(),
                     [&](EnergyStatus &block) { return factor * valueOf(block); });
      entry["block"] = blocks;
      entry["mean"] = factor * valueOf(computedAverage.first);
      entry["confidence"] = factor * valueOf(computedAverage.second);
    };

    for (std::size_t k = 0; k < components.size(); k++)
    {
      for (std::size_t l = k; l < components.size(); l++)
      {
        // (the pair k-l and l-k together, as the text report has them)
        const double factor = (k == l) ? toKelvin : 2.0 * toKelvin;
        nlohmann::json &entry =
            status["Molecule-Molecule"][std::format("{}-{}", components[k].name, components[l].name)];
        put(entry["total"], factor, [k, l](EnergyStatus &e) { return e.componentEnergy(k, l).totalInter.energy; });
        put(entry["vanDerWaals"], factor,
            [k, l](EnergyStatus &e) { return e.componentEnergy(k, l).VanDerWaals.energy; });
        put(entry["tailCorrection"], factor,
            [k, l](EnergyStatus &e) { return e.componentEnergy(k, l).VanDerWaalsTailCorrection.energy; });
        put(entry["coulombReal"], factor,
            [k, l](EnergyStatus &e) { return e.componentEnergy(k, l).CoulombicReal.energy; });
        put(entry["coulombFourier"], factor,
            [k, l](EnergyStatus &e) { return e.componentEnergy(k, l).CoulombicFourier.energy; });
      }
    }

    static constexpr std::array<std::pair<const char *, double EnergyIntra::*>, 15> intraTerms{{
        {"bond", &EnergyIntra::bond},
        {"ureyBradley", &EnergyIntra::ureyBradley},
        {"bend", &EnergyIntra::bend},
        {"inversionBend", &EnergyIntra::inversionBend},
        {"outOfPlaneBend", &EnergyIntra::outOfPlaneBend},
        {"torsion", &EnergyIntra::torsion},
        {"improperTorsion", &EnergyIntra::improperTorsion},
        {"bondBond", &EnergyIntra::bondBond},
        {"bondBend", &EnergyIntra::bondBend},
        {"bondTorsion", &EnergyIntra::bondTorsion},
        {"bendBend", &EnergyIntra::bendBend},
        {"bendTorsion", &EnergyIntra::bendTorsion},
        {"cmap", &EnergyIntra::cmap},
        {"vanDerWaals", &EnergyIntra::vanDerWaals},
        {"coulomb", &EnergyIntra::coulomb},
    }};
    for (std::size_t k = 0; k < components.size(); k++)
    {
      nlohmann::json &entry = status["Intra-Molecule"][components[k].name];
      const auto total = [k](const EnergyStatus &e) { return e.intraComponentEnergies[k].total().energy; };
      put(entry["total"], toKelvin, total);
      // The terms of a molecule compensate one another: the error of their sum follows from the block values of the
      // sum, and is not the sum of the errors of the terms.
      entry["total"]["confidence"] = toKelvin * statistics(total).second;
      for (const auto &[name, member] : intraTerms)
      {
        put(entry[name], toKelvin, [k, member](EnergyStatus &e) { return e.intraComponentEnergies[k].*member; });
      }
    }

    put(status["translationalKineticEnergy"], toKelvin, [](EnergyStatus &e) { return e.translationalKineticEnergy; });
    put(status["rotationalKineticEnergy"], toKelvin, [](EnergyStatus &e) { return e.rotationalKineticEnergy; });
    put(status["noseHooverEnergy"], toKelvin, [](EnergyStatus &e) { return e.noseHooverEnergy; });
    for (std::size_t k = 0; k < components.size(); ++k)
    {
      if (computedAverage.first.componentEnergy(k, k).directPolarizationTotal == 0.0) continue;
      auto& target = status["directPolarizationByTarget"][components[k].name];
      put(target["total"], toKelvin, [k](EnergyStatus& e) { return e.componentEnergy(k, k).directPolarizationTotal; });
      if (computedAverage.first.numberOfFrameworks)
        put(target["framework"], toKelvin,
            [k](EnergyStatus& e) { return e.frameworkComponentEnergy(0, k).directPolarization; });
      for (std::size_t l = 0; l < components.size(); ++l)
        put(target["fromComponent"][components[l].name], toKelvin,
            [k, l](EnergyStatus& e) { return e.componentEnergy(k, l).directPolarization; });
    }
    put(status["polarizationEnergy"], toKelvin, [](EnergyStatus &e) { return e.polarizationEnergy.energy; });
    put(status["crossLinkEnergy"], toKelvin, [](EnergyStatus &e) { return e.crossLinkEnergy.energy; });
    put(status["frameworkEnergy"], toKelvin, [](EnergyStatus &e) { return e.frameworkEnergy.energy; });
    // (the total holds it, and the text report prints it: without it the terms did not add up to the total)
    if (computedAverage.first.mbxEnergy.energy != 0.0 ||
        std::ranges::any_of(blockEnergies, [](const EnergyStatus& e) { return e.mbxEnergy.energy != 0.0; }))
    {
      put(status["mbxEnergy"], toKelvin, [](EnergyStatus& e) { return e.mbxEnergy.energy; });
    }
    if (computedAverage.first.phastMBD.energy != 0.0 ||
        std::ranges::any_of(blockEnergies, [](const EnergyStatus& e) { return e.phastMBD.energy != 0.0; }))
    {
      put(status["phastMBD"], toKelvin, [](EnergyStatus& e) { return e.phastMBD.energy; });
    }
  }

  double prefactor = Units::EnergyToKelvin;
  std::vector<double> tmp(numberOfBlocks);
  std::transform(blockEnergies.begin(), blockEnergies.end(), tmp.begin(),
                 [prefactor](EnergyStatus &block) { return prefactor * block.totalEnergy.energy; });
  status["totalEnergy"]["block"] = tmp;
  status["totalEnergy"]["mean"] = prefactor * computedAverage.first.totalEnergy.energy;
  status["totalEnergy"]["confidence"] = prefactor * computedAverage.second.totalEnergy.energy;

  return status;
}

std::string PropertyEnergy::repr() const
{
  std::ostringstream stream;

  // the average over the blocks (the first block's raw sum was printed, and read past the end without blocks)
  std::print(stream, "{}\n", averaged().repr());

  return stream.str();
}
