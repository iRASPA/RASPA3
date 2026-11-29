module;

module property_msd;

import std;

import archive;
import double3;
import double3x3;
import double4;
import atom;
import simulationbox;
import forcefield;
import component;
import averages;
import mean_squared_displacement_data;

// exact integer power, avoids floating-point round-off of std::pow
static std::size_t integerPower(std::size_t base, std::size_t exponent)
{
  std::size_t result{1uz};
  for (std::size_t i = 0; i < exponent; ++i)
  {
    result *= base;
  }
  return result;
}

void PropertyMeanSquaredDisplacement::addSample(std::size_t currentCycle, std::vector<Molecule> &moleculeData,
                                                const double3x3 &cell)
{
  if (currentCycle % sampleEvery != 0uz) return;

  // the order-N MSD algorithm tracks molecules by index and requires a fixed number of molecules
  if (moleculeData.size() != numberOfParticles)
  {
    throw std::runtime_error(std::format(
        "PropertyMeanSquaredDisplacement: the number of molecules changed from {} to {}; computing the MSD requires "
        "a fixed number of molecules (do not combine 'ComputeMSD' with insertion/deletion moves)\n",
        numberOfParticles, moleculeData.size()));
  }

  // the positions without the affine motion of the cell since the previous sample (see the interface)
  if (trackedPositions.size() != moleculeData.size())
  {
    trackedPositions.resize(moleculeData.size());
    for (std::size_t i = 0; i != moleculeData.size(); ++i) trackedPositions[i] = moleculeData[i].centerOfMassPosition;
  }
  else
  {
    const bool sameCell = cell.ax == previousCell.ax && cell.ay == previousCell.ay && cell.az == previousCell.az &&
                          cell.bx == previousCell.bx && cell.by == previousCell.by && cell.bz == previousCell.bz &&
                          cell.cx == previousCell.cx && cell.cy == previousCell.cy && cell.cz == previousCell.cz;
    const double3x3 deformation = sameCell ? double3x3::identity() : cell * previousCell.inverse();
    for (std::size_t i = 0; i != moleculeData.size(); ++i)
    {
      const double3 affine = sameCell ? previousPositions[i] : deformation * previousPositions[i];
      trackedPositions[i] += moleculeData[i].centerOfMassPosition - affine;
    }
  }
  previousPositions.resize(moleculeData.size());
  for (std::size_t i = 0; i != moleculeData.size(); ++i) previousPositions[i] = moleculeData[i].centerOfMassPosition;
  previousCell = cell;

  // determine current number of blocks
  numberOfBlocksMSD = 1;
  std::size_t p = countMSD / numberOfBlockElementsMSD;
  while (p != 0)
  {
    ++numberOfBlocksMSD;
    p /= numberOfBlockElementsMSD;
  }

  if (numberOfBlocksMSD > maxNumberOfBlocksMSD)
  {
    blockLengthMSD.resize(numberOfBlocksMSD);
    maxNumberOfBlocksMSD = numberOfBlocksMSD;

    msdSelfCount.resize(numberOfBlocksMSD,
                        std::vector<std::vector<std::size_t>>(numberOfComponents,
                                                              std::vector<std::size_t>(numberOfBlockElementsMSD, 0uz)));
    blockDataMSDSelf.resize(numberOfBlocksMSD,
                            std::vector<std::vector<double3>>(
                                numberOfParticles, std::vector<double3>(numberOfBlockElementsMSD, double3())));
    msdSelf.resize(numberOfBlocksMSD,
                   std::vector<std::vector<double4>>(numberOfComponents,
                                                     std::vector<double4>(numberOfBlockElementsMSD, double4())));

    msdOnsagerCount.resize(numberOfBlocksMSD,
                           std::vector<std::vector<std::size_t>>(
                               numberOfComponents, std::vector<std::size_t>(numberOfBlockElementsMSD, 0uz)));
    blockDataMSDOnsager.resize(numberOfBlocksMSD,
                               std::vector<std::vector<double3>>(
                                   numberOfComponents, std::vector<double3>(numberOfBlockElementsMSD, double3())));
    msdOnsager.resize(
        numberOfBlocksMSD,
        std::vector<std::vector<std::vector<double4>>>(
            numberOfComponents, std::vector<std::vector<double4>>(
                                    numberOfComponents, std::vector<double4>(numberOfBlockElementsMSD, double4()))));
  }

  for (std::size_t currentBlock = 0; currentBlock < numberOfBlocksMSD; currentBlock++)
  {
    // test for blocking operation: CountMSD is a multiple of NumberOfBlockElementsMSD^CurrentBlock
    if (countMSD % integerPower(numberOfBlockElementsMSD, currentBlock) == 0)
    {
      // increase the current block-length
      blockLengthMSD[currentBlock]++;

      // limit length to numberOfBlockElementsMSD
      std::size_t currentBlocklength = std::min(blockLengthMSD[currentBlock], numberOfBlockElementsMSD);

      std::size_t molecule_index{0};
      for (std::size_t i = 0; i != numberOfComponents; ++i)
      {
        // self diffusion
        for (std::size_t m = 0; m != numberOfMoleculesPerComponent[i]; ++m)
        {
          double3 value = trackedPositions[molecule_index];

          std::shift_right(begin(blockDataMSDSelf[currentBlock][molecule_index]),
                           end(blockDataMSDSelf[currentBlock][molecule_index]), 1);

          blockDataMSDSelf[currentBlock][molecule_index][0] = value;

          // k = 0 is the zero-lag displacement and is never output, skip it
          for (std::size_t k = 1; k < currentBlocklength; ++k)
          {
            // msd for each component
            ++msdSelfCount[currentBlock][i][k];

            double dr_x = blockDataMSDSelf[currentBlock][molecule_index][k].x - value.x;
            double dr_y = blockDataMSDSelf[currentBlock][molecule_index][k].y - value.y;
            double dr_z = blockDataMSDSelf[currentBlock][molecule_index][k].z - value.z;

            double msd_x = dr_x * dr_x;
            double msd_y = dr_y * dr_y;
            double msd_z = dr_z * dr_z;

            msdSelf[currentBlock][i][k].x += msd_x;
            msdSelf[currentBlock][i][k].y += msd_y;
            msdSelf[currentBlock][i][k].z += msd_z;
            msdSelf[currentBlock][i][k].w += msd_x + msd_y + msd_z;
          }

          ++molecule_index;
        }
      }

      molecule_index = 0;
      std::vector<double3> value_onsager(numberOfComponents);
      for (std::size_t i = 0; i != numberOfComponents; ++i)
      {
        // self diffusion
        for (std::size_t m = 0; m != numberOfMoleculesPerComponent[i]; ++m)
        {
          double3 value = trackedPositions[molecule_index];
          value_onsager[i] += value;
          ++molecule_index;
        }
      }

      for (std::size_t i = 0; i != numberOfComponents; ++i)
      {
        std::shift_right(begin(blockDataMSDOnsager[currentBlock][i]), end(blockDataMSDOnsager[currentBlock][i]), 1);
        blockDataMSDOnsager[currentBlock][i][0] = value_onsager[i];
      }

      // k = 0 is the zero-lag displacement and is never output, skip it
      for (std::size_t k = 1; k < currentBlocklength; k++)
      {
        for (std::size_t i = 0; i != numberOfComponents; ++i)
        {
          ++msdOnsagerCount[currentBlock][i][k];
          for (std::size_t j = 0; j != numberOfComponents; ++j)
          {
            double msd_x = (blockDataMSDOnsager[currentBlock][i][k].x - value_onsager[i].x) *
                           (blockDataMSDOnsager[currentBlock][j][k].x - value_onsager[j].x);
            double msd_y = (blockDataMSDOnsager[currentBlock][i][k].y - value_onsager[i].y) *
                           (blockDataMSDOnsager[currentBlock][j][k].y - value_onsager[j].y);
            double msd_z = (blockDataMSDOnsager[currentBlock][i][k].z - value_onsager[i].z) *
                           (blockDataMSDOnsager[currentBlock][j][k].z - value_onsager[j].z);

            msdOnsager[currentBlock][i][j][k].x += msd_x;
            msdOnsager[currentBlock][i][j][k].y += msd_y;
            msdOnsager[currentBlock][i][j][k].z += msd_z;
            msdOnsager[currentBlock][i][j][k].w += msd_x + msd_y + msd_z;
          }
        }
      }
    }
  }

  ++countMSD;
}

std::vector<std::vector<MeanSquaredDisplacementData>> PropertyMeanSquaredDisplacement::result()
{
  std::vector<std::vector<MeanSquaredDisplacementData>> results(numberOfComponents);

  for (std::size_t i = 0; i != numberOfComponents; ++i)
  {
    for (std::size_t currentBlock = 0; currentBlock < numberOfBlocksMSD; ++currentBlock)
    {
      std::size_t currentBlocklength = std::min(blockLengthMSD[currentBlock], numberOfBlockElementsMSD);
      double dt = static_cast<double>(sampleEvery) * (usesCycles() ? 1.0 : timeStep) *
                  static_cast<double>(integerPower(numberOfBlockElementsMSD, currentBlock));
      for (std::size_t k = 1; k < currentBlocklength; ++k)
      {
        if (msdSelfCount[currentBlock][i][k] > 0)
        {
          double fac = 1.0 / static_cast<double>(msdSelfCount[currentBlock][i][k]);

          results[i].push_back(MeanSquaredDisplacementData(
                               static_cast<double>(k) * dt, 
                               fac * msdSelf[currentBlock][i][k].w,
                               fac * msdSelf[currentBlock][i][k].x, 
                               fac * msdSelf[currentBlock][i][k].y,
                               fac * msdSelf[currentBlock][i][k].z, 
                               static_cast<double>(msdSelfCount[currentBlock][i][k])));
        }
      }
    }
  }
  return results;
}

void PropertyMeanSquaredDisplacement::writeOutput(std::size_t systemId, const std::vector<Component> &components,
                                                  std::size_t currentCycle)
{
  if (!writeEvery.has_value()) return;

  if (currentCycle % writeEvery.value() != 0uz) return;

  if (countMSD == 0uz) return;

  std::filesystem::create_directory("msd");

  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    std::ofstream stream_msd_self_output(std::format("msd/msd_self_{}.s{}.txt", components[i].name, systemId));

    stream_msd_self_output << std::format("# msd, number of counts: {}\n", countMSD);
    stream_msd_self_output << (usesCycles() ? "# column 1: time [cycles]\n" : "# column 1: time [ps]\n");
    stream_msd_self_output << "# column 2: msd xyz [A^2]\n";
    stream_msd_self_output << "# column 3: msd x [A^2]\n";
    stream_msd_self_output << "# column 4: msd y [A^2]\n";
    stream_msd_self_output << "# column 5: msd z [A^2]\n";
    stream_msd_self_output << "# column 6: number of samples [-]\n";

    for (std::size_t currentBlock = 0; currentBlock < numberOfBlocksMSD; ++currentBlock)
    {
      std::size_t currentBlocklength = std::min(blockLengthMSD[currentBlock], numberOfBlockElementsMSD);
      double dt = static_cast<double>(sampleEvery) * (usesCycles() ? 1.0 : timeStep) *
                  static_cast<double>(integerPower(numberOfBlockElementsMSD, currentBlock));
      for (std::size_t k = 1; k < currentBlocklength; ++k)
      {
        if (msdSelfCount[currentBlock][i][k] > 0)
        {
          double fac = 1.0 / static_cast<double>(msdSelfCount[currentBlock][i][k]);

          stream_msd_self_output << std::format(
              "{} {} {} {} {} (count: {})\n", static_cast<double>(k) * dt, fac * msdSelf[currentBlock][i][k].w,
              fac * msdSelf[currentBlock][i][k].x, fac * msdSelf[currentBlock][i][k].y,
              fac * msdSelf[currentBlock][i][k].z, msdSelfCount[currentBlock][i][k]);
        }
      }
    }
  }

  // Onsager MSDs are normalized by the total number of molecules, making them symmetric in (i,j)
  std::size_t totalNumberOfMolecules =
      std::accumulate(numberOfMoleculesPerComponent.begin(), numberOfMoleculesPerComponent.end(), 0uz);

  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    for (std::size_t j = 0; j < numberOfComponents; ++j)
    {
      std::ofstream stream_msd_collective_output(
          std::format("msd/msd_onsager_{}_{}.s{}.txt", components[i].name, components[j].name, systemId));

      stream_msd_collective_output << std::format("# msd, number of counts: {}\n", countMSD);
      stream_msd_collective_output << std::format(
          "# normalization: 1/N with N the total number of molecules ({}), symmetric in the components\n",
          totalNumberOfMolecules);
      stream_msd_collective_output << (usesCycles() ? "# column 1: time [cycles]\n" : "# column 1: time [ps]\n");
      stream_msd_collective_output << "# column 2: msd xyz [A^2]\n";
      stream_msd_collective_output << "# column 3: msd x [A^2]\n";
      stream_msd_collective_output << "# column 4: msd y [A^2]\n";
      stream_msd_collective_output << "# column 5: msd z [A^2]\n";
      stream_msd_collective_output << "# column 6: number of samples [-]\n";

      for (std::size_t currentBlock = 0; currentBlock < numberOfBlocksMSD; ++currentBlock)
      {
        std::size_t currentBlocklength = std::min(blockLengthMSD[currentBlock], numberOfBlockElementsMSD);
        double dt = static_cast<double>(sampleEvery) * (usesCycles() ? 1.0 : timeStep) *
                    static_cast<double>(integerPower(numberOfBlockElementsMSD, currentBlock));
        for (std::size_t k = 1; k < currentBlocklength; ++k)
        {
          if (msdOnsagerCount[currentBlock][i][k] > 0)
          {
            double fac = totalNumberOfMolecules > 0
                             ? 1.0 / static_cast<double>(totalNumberOfMolecules * msdOnsagerCount[currentBlock][i][k])
                             : 0.0;

            stream_msd_collective_output << std::format(
                "{} {} {} {} {} (count: {})\n", static_cast<double>(k) * dt, fac * msdOnsager[currentBlock][i][j][k].w,
                fac * msdOnsager[currentBlock][i][j][k].x, fac * msdOnsager[currentBlock][i][j][k].y,
                fac * msdOnsager[currentBlock][i][j][k].z, msdOnsagerCount[currentBlock][i][k]);
          }
        }
      }
    }
  }
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyMeanSquaredDisplacement &msd)
{
  archive << msd.versionNumber;

  archive << msd.numberOfMoleculesPerComponent;
  archive << msd.numberOfComponents;
  archive << msd.numberOfParticles;
  archive << msd.timeStep;
  archive << msd.numberOfBlockElementsMSD;
  archive << msd.sampleEvery;
  archive << msd.writeEvery;
  archive << msd.maxNumberOfBlocksMSD;
  archive << msd.countMSD;
  archive << msd.numberOfBlocksMSD;
  archive << msd.blockLengthMSD;

  archive << msd.msdSelfCount;
  archive << msd.blockDataMSDSelf;
  archive << msd.msdSelf;

  archive << msd.msdOnsagerCount;
  archive << msd.blockDataMSDOnsager;
  archive << msd.msdOnsager;

  archive << msd.trackedPositions;
  archive << msd.previousPositions;
  archive << msd.previousCell;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyMeanSquaredDisplacement &msd)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > msd.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'PropertyMeanSquaredDisplacement' at line {} in file {}\n",
                    location.line(), location.file_name()));
  }

  archive >> msd.numberOfMoleculesPerComponent;
  archive >> msd.numberOfComponents;
  archive >> msd.numberOfParticles;
  archive >> msd.timeStep;
  archive >> msd.numberOfBlockElementsMSD;
  archive >> msd.sampleEvery;
  archive >> msd.writeEvery;
  archive >> msd.maxNumberOfBlocksMSD;
  archive >> msd.countMSD;
  archive >> msd.numberOfBlocksMSD;
  archive >> msd.blockLengthMSD;

  archive >> msd.msdSelfCount;
  archive >> msd.blockDataMSDSelf;
  archive >> msd.msdSelf;

  archive >> msd.msdOnsagerCount;
  archive >> msd.blockDataMSDOnsager;
  archive >> msd.msdOnsager;

  // (a restart of before the tracked positions starts them at the next sample: their origin is shifted by the
  // affine motion up to then, which the displacements from the stored blocks carry once)
  if (versionNumber >= 2)
  {
    archive >> msd.trackedPositions;
    archive >> msd.previousPositions;
    archive >> msd.previousCell;
  }

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyMeanSquaredDisplacement: Error in binary restart\n"));
  }
#endif

  return archive;
}
