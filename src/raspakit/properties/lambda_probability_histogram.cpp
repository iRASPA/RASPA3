module;

module property_lambda_probability_histogram;

import std;

import archive;
import units;
import stringutils;
import averages;
import json;

void PropertyLambdaProbabilityHistogram::WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase,
                                                             bool containsTheFractionalMolecule,
                                                             [[maybe_unused]] double value)
{
  switch (phase)
  {
    case PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize:
      WangLandauScalingFactor = 0.01;
      std::fill(histogram.begin(), histogram.end(), 0.0);
      break;
    case PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample:
      // assert(currentBin >= 0 && currentBin < numberOfSamplePoints);
      if (containsTheFractionalMolecule)
      {
        biasFactor[currentBin] -= WangLandauScalingFactor;
        histogram[currentBin] += 1.0;
      }
      break;
    case PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactorsWhenFlat:
      if (!wangLandauHistogramIsFlat()) break;
      [[fallthrough]];
    case PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors:
    {
      WangLandauScalingFactor *= 0.5;
      std::fill(histogram.begin(), histogram.end(), 0.0);
      occupancyCount = 0;
      occupancyTotal = 0;

      // std::vector<double>::iterator maxValueIterator = std::max_element(histogram.begin(), histogram.end());
      // double maximumValue = *maxValueIterator;

      // std::print("biasing factors: {}\n", biasFactor);
      //
      // bool allBinsAtLeast90PercentOfThisValue = true;
      // for(std::size_t i = 0; i < histogram.size(); ++i)
      //{
      //   if (histogram[i] < 0.9 * maximumValue)
      //   {
      //     allBinsAtLeast90PercentOfThisValue = false;
      //     break;
      //   }
      // }
      // if (allBinsAtLeast90PercentOfThisValue)
      //{
      //   std::print("rescaling!\n");
      //   WangLandauScalingFactor *= 0.5;
      //   std::fill(histogram.begin(), histogram.end(), 0.0);
      //   occupancyCount = 0;
      //   occupancyTotal = 0;
      // }
    }
    break;
    case PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize:
      std::fill(histogram.begin(), histogram.end(), 0.0);
      break;
  }
}

std::pair<std::vector<double>, std::vector<double>>
PropertyLambdaProbabilityHistogram::result()
{
  std::pair<std::vector<double>, std::vector<double>> histogram_avg = averageProbabilityHistogram();

  double totalHistogram = std::accumulate(histogram_avg.first.begin(), histogram_avg.first.end(), 0.0);
  double normalize = totalHistogram > 0.0 ? static_cast<double>(numberOfSamplePoints) / totalHistogram : 0.0;

  for (double &value : histogram_avg.first)
  {
    value *= normalize;
  }
  for (double &value : histogram_avg.second)
  {
    value *= normalize;
  }

  return histogram_avg;
}

std::string PropertyLambdaProbabilityHistogram::writeAveragesStatistics(double beta,
                                                                        std::optional<double> imposedChemicalPotential,
                                                                        std::optional<double> imposedFugacity,
                                                                        const std::vector<double>* partnerBias) const
{
  std::ostringstream stream;
  const bool betweenBoxes = partnerBias != nullptr;
  const std::vector<double> bias = sampledBias(partnerBias);

  double conv = Units::EnergyToKelvin;
  // (a histogram without sample points has nothing to report, and no last bin)
  if (numberOfSamplePoints == 0uz) return {};
  std::size_t lastBin = numberOfSamplePoints - 1;

  std::print(stream, "    Lambda histogram and bias:\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  std::pair<std::vector<double>, std::vector<double>> histogram_avg = averageProbabilityHistogram();

  double totalHistogram = std::accumulate(histogram_avg.first.begin(), histogram_avg.first.end(), 0.0);
  double normalize = totalHistogram > 0.0 ? static_cast<double>(numberOfSamplePoints) / totalHistogram : 0.0;
  for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
  {
    std::print(stream, "{}{:2d}-{:4f} (lambda) P: {: .5e} +/- {:.5e} bias: {: .5e} [-]\n", "    ", i,
               coordinate(i), normalize * histogram_avg.first[i], normalize * histogram_avg.second[i],
               biasFactor[i]);
  }
  std::print(stream, "\n\n");

  std::pair<double, double> idealGasChemicalPotential = averageIdealGasChemicalPotential(beta);

  std::pair<std::vector<double>, std::vector<double>> freeEnergy = averageLandauFreeEnergyHistogram(beta, partnerBias);
  std::pair<double, double> excessChemicalPotential = averageExcessChemicalPotential(beta);
  // (without samples at both ends of the lambda path there is no estimate, and no bias to add to it: the bias
  // difference alone was reported as the excess chemical potential)
  // (between two boxes the energy of the isolated molecule is that of both ends and drops out: what
  // 'averageExcessChemicalPotential' took off is put back)
  double excessChemicalPotentialBias =
      sampledAtBothEnds() ? (bias[lastBin] - bias[0]) / beta + (betweenBoxes ? isolatedMoleculeEnergy : 0.0) : 0.0;
  std::pair<double, double> totalChemicalPotential = averageTotalChemicalPotential(beta, excessChemicalPotentialBias);

  std::pair<double, double> measuredFugacity = averageFugacity(beta, excessChemicalPotentialBias);

  std::print(stream, "    Lambda statistics:\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  if (betweenBoxes)
  {
    // the lambda of the two boxes of the conventional Gibbs CFCMC moves: see the declaration
    // (The bias of the other box is not known where the two boxes were never brought together: the output of a run
    // that is read back from a restart file and has no cycles left. The header said 'both boxes' there too, over
    // free energies with the bias of this box taken out alone.)
    if (partnerBias->size() == biasFactor.size())
    {
      std::print(stream, "    (the fractional molecules of the two boxes share this lambda: the free energies are those\n"
                         "     of the pair of boxes, with the biases of both boxes taken out)\n");
    }
    else
    {
      std::print(stream, "    (the fractional molecules of the two boxes share this lambda: the free energies are those\n"
                         "     of the pair of boxes)\n"
                         "    WARNING: the bias of the other box is not known here: the bias of this box alone is taken\n"
                         "             out, and the free energies below still hold that of the other box\n");
    }
    if (!sampledAtBothEnds())
    {
      std::print(stream, "    WARNING: lambda = 0 and lambda = 1 were not both sampled: the difference of the excess\n"
                         "             chemical potentials below is not defined (zero)\n");
    }
    double minimum = 0.0;
    bool found = false;
    for (std::size_t bin = 0; bin < freeEnergy.first.size(); ++bin)
    {
      if (!(histogram_avg.first[bin] > 0.0)) continue;
      if (!found || freeEnergy.first[bin] < minimum) minimum = freeEnergy.first[bin];
      found = true;
    }
    const bool reduced = Units::unitSystem == Units::System::ReducedUnits;
    const double factor = reduced ? beta : conv;
    const std::string_view unit = reduced ? "-" : "K";
    for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
    {
      std::print(stream, "{}{:2d}-{:4f} (lambda) Free energy: {:.6e} +/- {:.6e} [{}]\n", "    ", i, coordinate(i),
                 histogram_avg.first[i] > 0.0 ? factor * (freeEnergy.first[i] - minimum) : 0.0,
                 factor * freeEnergy.second[i], unit);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::print(stream, "    {}Excess chemical potential of this box less that of the other box:\n"
                       "    {}\n",
               reduced ? "Beta * " : "", reduced ? "-(ln(P(lambda=1))-ln(P(lambda=0)))" : "-(ln(P(lambda=1))-ln(P(lambda=0)))/Beta");
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      const double blockAverage =
          blockSampledAtBothEnds(blockIndex)
              ? averagedExcessChemicalPotential(blockIndex, beta) + excessChemicalPotentialBias
              : 0.0;
      std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, factor * blockAverage);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::print(stream, "    Difference of the excess chemical potentials: {: .6e} +/- {: .6e} [{}]\n",
               factor * (excessChemicalPotential.first + excessChemicalPotentialBias),
               factor * excessChemicalPotential.second, unit);
    if (!reduced)
    {
      std::print(stream, "    Difference of the excess chemical potentials: {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * (excessChemicalPotential.first + excessChemicalPotentialBias),
                 Units::EnergyToKJPerMol * excessChemicalPotential.second);
    }
    std::print(stream, "\n\n");
    return stream.str();
  }
  // Without whole molecules (a single fractional molecule in an otherwise empty box) there is no density and no
  // ideal-gas term, and without samples at both ends of the lambda path no excess term: the total chemical potential
  // and the measured fugacity have no estimate and are printed as zero (the remaining terms alone were printed as if
  // they were the whole).
  if (!(averagedDensity() > 0.0))
  {
    std::print(stream, "    WARNING: the average density is zero (no whole molecules): the ideal-gas chemical potential,\n"
                       "             the total chemical potential and the measured fugacity below are not defined (zero)\n");
  }
  else if (!sampledAtBothEnds())
  {
    std::print(stream, "    WARNING: lambda = 0 and lambda = 1 were not both sampled: the excess and total chemical\n"
                       "             potentials and the measured fugacity below are not defined (zero)\n");
  }

  // the profile is reported relative to its minimum; the minimum is kept in internal energy units and
  // converted with the profile (converting it alone, as was done, mixed units in the reduced-units branch)
  // (over the sampled bins: an unsampled bin is left at zero, which is no free energy, and taken as the minimum
  // it shifted the profile)
  double minimum_free_energy = 0.0;
  {
    bool found = false;
    for (std::size_t bin = 0; bin < freeEnergy.first.size(); ++bin)
    {
      if (!(histogram_avg.first[bin] > 0.0)) continue;
      if (!found || freeEnergy.first[bin] < minimum_free_energy) minimum_free_energy = freeEnergy.first[bin];
      found = true;
    }
  }
  // (an unsampled bin stays at zero, its stand-in, rather than minus the minimum)
  auto shiftedFreeEnergy = [&](std::size_t bin)
  { return histogram_avg.first[bin] > 0.0 ? freeEnergy.first[bin] - minimum_free_energy : 0.0; };

  switch (Units::unitSystem)
  {
    case Units::System::RASPA:
    {
      for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
      {
        std::print(stream, "{}{:2d}-{:4f} (lambda) Free energy: {:.6e} +/- {:.6e} [K]\n", "    ", i,
                   coordinate(i), conv * shiftedFreeEnergy(i),
                   conv * freeEnergy.second[i]);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential: -(ln(P(lambda=1))-ln(P(lambda=0)))/Beta\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        // (a block without samples at both ends has no estimate: zero, not the bias difference)
        double blockAverage = blockSampledAtBothEnds(blockIndex)
                                  ? averagedExcessChemicalPotential(blockIndex, beta)
                                  : -excessChemicalPotentialBias;
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex,
                   conv * (blockAverage + excessChemicalPotentialBias));
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential:    {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * (excessChemicalPotential.first + excessChemicalPotentialBias),
                 Units::EnergyToKelvin * excessChemicalPotential.second);
      std::print(stream, "    Ideal gas chemical potential: {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * idealGasChemicalPotential.first,
                 Units::EnergyToKelvin * idealGasChemicalPotential.second);
      std::print(stream, "    Total chemical potential:     {: .6e} +/- {: .6e} [K]\n",
                 Units::EnergyToKelvin * totalChemicalPotential.first,
                 Units::EnergyToKelvin * totalChemicalPotential.second);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:   {: .6e} [K]\n",
                   Units::EnergyToKelvin * imposedChemicalPotential.value());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential:    {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * (excessChemicalPotential.first + excessChemicalPotentialBias),
                 Units::EnergyToKJPerMol * excessChemicalPotential.second);
      std::print(stream, "    Ideal gas chemical potential: {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * idealGasChemicalPotential.first,
                 Units::EnergyToKJPerMol * idealGasChemicalPotential.second);
      std::print(stream, "    Total chemical potential:     {: .6e} +/- {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * totalChemicalPotential.first,
                 Units::EnergyToKJPerMol * totalChemicalPotential.second);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:   {: .6e} [kJ/mol]\n",
                   Units::EnergyToKJPerMol * imposedChemicalPotential.value());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      if (imposedFugacity)
      {
        std::print(stream, "    Imposed fugacity:             {: .6e} [Pa]\n",
                   Units::PressureConversionFactor * imposedFugacity.value());
      }
      std::print(stream, "    Measured fugacity:            {: .6e} +/- {: .6e} [Pa]\n",
                 Units::PressureConversionFactor * measuredFugacity.first,
                 Units::PressureConversionFactor * measuredFugacity.second);
      break;
    }
    case Units::System::ReducedUnits:
    {
      for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
      {
        std::print(stream, "{}{:2d}-{:4f} (lambda) Free energy: {:.6e} +/- {:.6e} [-]\n", "    ", i,
                   coordinate(i), beta * shiftedFreeEnergy(i),
                   beta * freeEnergy.second[i]);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential: -(ln(P(lambda=1))-ln(P(lambda=0)))\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        // (a block without samples at both ends has no estimate: zero, not the bias difference)
        double blockAverage = blockSampledAtBothEnds(blockIndex)
                                  ? averagedExcessChemicalPotential(blockIndex, beta)
                                  : -excessChemicalPotentialBias;
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex,
                   beta * (blockAverage + excessChemicalPotentialBias));
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Beta * Excess chemical potential:    {: .6e} +/- {: .6e} [-]\n",
                 beta * (excessChemicalPotential.first + excessChemicalPotentialBias),
                 beta * excessChemicalPotential.second);
      std::print(stream, "    Beta * Ideal gas chemical potential: {: .6e} +/- {: .6e} [-]\n",
                 beta * idealGasChemicalPotential.first, beta * idealGasChemicalPotential.second);
      std::print(stream, "    Beta * Total chemical potential:     {: .6e} +/- {: .6e} [-]\n",
                 beta * totalChemicalPotential.first, beta * totalChemicalPotential.second);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Beta * Imposed chemical potential:   {: .6e} [-]\n",
                   beta * imposedChemicalPotential.value());
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "    Excess chemical potential:    {: .6e} +/- {: .6e} [{}]\n",
                 (excessChemicalPotential.first + excessChemicalPotentialBias), excessChemicalPotential.second,
                 Units::unitOfEnergyString);
      std::print(stream, "    Ideal gas chemical potential: {: .6e} +/- {: .6e} [{}]\n",
                 idealGasChemicalPotential.first, idealGasChemicalPotential.second, Units::unitOfEnergyString);
      std::print(stream, "    Total chemical potential:     {: .6e} +/- {: .6e} [{}]\n", totalChemicalPotential.first,
                 totalChemicalPotential.second, Units::unitOfEnergyString);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:   {: .6e} [{}]\n", imposedChemicalPotential.value(),
                   Units::unitOfEnergyString);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      if (imposedFugacity)
      {
        std::print(stream, "    Imposed fugacity:             {: .6e} [{}]\n",
                   Units::PressureConversionFactor * imposedFugacity.value(), Units::unitOfPressureString);
      }
      std::print(stream, "    Measured fugacity:            {: .6e} +/- {: .6e} [{}]\n",
                 Units::PressureConversionFactor * measuredFugacity.first,
                 Units::PressureConversionFactor * measuredFugacity.second, Units::unitOfPressureString);
      break;
    }
  }

  std::print(stream, "\n\n");
  return stream.str();
}

std::string PropertyLambdaProbabilityHistogram::writeDUdLambdaStatistics(double beta,
                                                                         std::optional<double> imposedChemicalPotential,
                                                                         std::optional<double> imposedFugacity,
                                                                         bool betweenBoxes) const
{
  std::ostringstream stream;

  if (computeDUdlambda)
  {
    std::print(stream, "    Thermodynamic integration (dU/dlambda)\n");
    std::print(stream, "    ====================================================================================================================\n\n");

    double conv = Units::EnergyToKelvin;
    std::pair<std::vector<double>, std::vector<double>> dudlambda = averageDuDlambda();
    for (std::size_t binIndex = 0; binIndex < numberOfSamplePoints; ++binIndex)
    {
      std::print(stream, "{}{:2d}-{:5f} (lambda) <dU/dlambda>: {: .6e} +/- {:.6e} [{}/-]\n", "    ", binIndex,
                 coordinate(binIndex), conv * dudlambda.first[binIndex], conv * dudlambda.second[binIndex],
                 Units::displayedUnitOfEnergyString);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    if (pathIsRestricted())
    {
      // (the jump next to lambda = 0 that no average of dU/dlambda contains: 'averagedPocketFreeEnergy')
      std::print(stream, "    Fraction of the decoupled molecules outside the blocking pockets: {: .6e} [-]\n",
                 endSamples(endSamples(0uz).restricted() ? 0uz : 1uz).openFraction());
      // (no estimate where no sample at an end of the path is outside the pockets, -ln 0: it was printed as a free
      // energy of zero next to a fraction of zero, as if there were nothing to add)
      if (!endsAreOpen(endSamples(0uz), endSamples(1uz)))
      {
        std::print(stream, "    WARNING: no sample at this end of the path is outside the blocking pockets: the free\n"
                           "             energy of the pockets has no estimate, and the values below are not defined\n"
                           "             (zero)\n");
      }
      else
      {
        std::print(stream, "    Free energy of the blocking pockets (in the values below):        {: .6e} [{}]\n",
                   Units::EnergyToKelvin * averagedPocketFreeEnergy(beta), Units::displayedUnitOfEnergyString);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    }
    // The lambda the two boxes of the conventional Gibbs CFCMC moves share: dU/dlambda is that of the fractional
    // molecule of this box, sampled where the other box holds a molecule coupled with 1 - lambda. Its integral is
    // the part of this box in the free-energy difference of the pair, the excess chemical potential of this box
    // less that of the other being the integral of this box less that of the other. With the density of this box
    // it was printed as the total chemical potential and the fugacity of the box, which no single box of the pair
    // has along this lambda.
    if (betweenBoxes)
    {
      std::print(stream, "    (the fractional molecules of the two boxes share this lambda: the integral below is the\n"
                         "     part of this box, and the integral of this box less that of the other box the\n"
                         "     difference of their excess chemical potentials)\n");
      std::print(stream, "    Integral of du/dlambda of this box over lambda (Simpson's rule)\n");
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        std::print(stream, "        Block[ {:2d}] {}\n", blockIndex,
                   Units::EnergyToKelvin * averagedExcessChemicalPotentialDUdlambda(blockIndex, beta));
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
      const std::pair<double, double> integral = averageExcessChemicalPotentialDUdlambda(beta);
      for (const auto& [factor, unit] : Units::reportedEnergyUnits())
      {
        std::print(stream, "    Integral of du/dlambda of this box: {: .6e} +/- {: .6e} [{}]\n", factor * integral.first,
                   factor * integral.second, unit);
      }
      std::print(stream, "\n\n");
      return stream.str();
    }
    std::print(stream, "    Excess chemical potential: integral du/dlambda over lambda (Simpson's rule)\n");
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      double blockAverage = averagedExcessChemicalPotentialDUdlambda(blockIndex, beta);
      std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, Units::EnergyToKelvin * blockAverage);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::pair<double, double> averageExcessChemicalPotentialDUDlambda = averageExcessChemicalPotentialDUdlambda(beta);
    std::pair<double, double> averageIdealGasChemicalPotentialDUDlambda = averageIdealGasChemicalPotential(beta);
    std::pair<double, double> averageTotalChemicalPotentialDUDlambda = averageTotalChemicalPotential(beta);
    std::pair<double, double> averageFugacityDUDlambda = averageFugacityDUdlambda(beta);
    for (const auto& [factor, unit] : Units::reportedEnergyUnits())
    {
      std::print(stream, "    Excess chemical potential:   {: .6e} +/- {: .6e} [{}]\n",
                 factor * averageExcessChemicalPotentialDUDlambda.first,
                 factor * averageExcessChemicalPotentialDUDlambda.second, unit);
      std::print(stream, "    Ideal chemical potential:    {: .6e} +/- {: .6e} [{}]\n",
                 factor * averageIdealGasChemicalPotentialDUDlambda.first,
                 factor * averageIdealGasChemicalPotentialDUDlambda.second, unit);
      std::print(stream, "    Total chemical potential:    {: .6e} +/- {: .6e} [{}]\n",
                 factor * averageTotalChemicalPotentialDUDlambda.first,
                 factor * averageTotalChemicalPotentialDUDlambda.second, unit);
      if (imposedChemicalPotential)
      {
        std::print(stream, "    Imposed chemical potential:  {: .6e} [{}]\n", factor * imposedChemicalPotential.value(),
                   unit);
      }
      std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    }
    if (imposedFugacity)
    {
      std::print(stream, "    Imposed fugacity:            {: .6e} [{}]\n",
                 Units::PressureConversionFactor * imposedFugacity.value(), Units::unitOfPressureString);
    }
    std::print(stream, "    Measured fugacity:           {: .6e} +/- {: .6e} [{}]\n",
               Units::PressureConversionFactor * averageFugacityDUDlambda.first,
               Units::PressureConversionFactor * averageFugacityDUDlambda.second, Units::unitOfPressureString);

    std::print(stream, "\n\n");
  }

  return stream.str();
}

void PropertyLambdaProbabilityHistogram::writeBiasingFile(std::filesystem::path path)
{
  std::ofstream stream(path, std::ios::out);

  nlohmann::json json;

  json["bias"] = biasFactor;

  stream << json.dump(2);
}

void PropertyLambdaProbabilityHistogram::readBiasingFile(std::filesystem::path path)
{
  std::ifstream input(path);
  if (!std::filesystem::is_regular_file(path) || !input)
  {
    throw std::runtime_error(
        std::format("[Lambda bias file]: '{}' not found, or not a readable file\n", path.string()));
  }

  nlohmann::basic_json<nlohmann::raspa_map> parsed_lambda_bias_data{};

  parsed_lambda_bias_data = nlohmann::json::parse(input);

  // (any other JSON file was read without a word, and the run started without a bias)
  if (!parsed_lambda_bias_data.contains("bias") || !parsed_lambda_bias_data["bias"].is_array())
  {
    throw std::runtime_error(std::format("[Lambda bias file]: '{}' has no list 'bias'\n", path.string()));
  }
  std::vector<double> lambda_bias_data = parsed_lambda_bias_data["bias"].get<std::vector<double>>();
  if (lambda_bias_data.empty())
  {
    throw std::runtime_error(std::format("[Lambda bias file]: '{}' holds no bias values\n", path.string()));
  }

  // resample bias-factor to take different vector size into account
  for (std::size_t i = 0; i < biasFactor.size(); ++i)
  {
    double lambda = static_cast<double>(i) * delta;

    // the nearest sample: i delta (M - 1) lands just below an integer for most i (0.3 * 20 = 5.9999...), and
    // truncating it read the preceding sample, so even a file of the same size came back shifted by one bin
    std::size_t index =
        std::min(static_cast<std::size_t>(std::llround(lambda * static_cast<double>(lambda_bias_data.size() - 1))),
                 lambda_bias_data.size() - 1);
    biasFactor[i] = lambda_bias_data[index];
  }
}

nlohmann::json PropertyLambdaProbabilityHistogram::jsonAveragesStatistics(
    double beta, std::optional<double> imposedChemicalPotential, std::optional<double> imposedFugacity,
    const std::vector<double>* partnerBias) const
{
  nlohmann::json status;
  const bool betweenBoxes = partnerBias != nullptr;
  const std::vector<double> bias = sampledBias(partnerBias);

  // (a histogram without sample points has nothing to report, and no last bin)
  if (numberOfSamplePoints == 0uz) return {};
  std::size_t lastBin = numberOfSamplePoints - 1;

  /*
  std::pair<std::vector<double>, std::vector<double>> histogram_avg = averageProbabilityHistogram();
  for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
  {
    std::print(stream, "{}{:2d}-{:4f} (lambda) P: {: .5e} +/- {:.5e} bias: {: .5e} [-]\n", "    ", i,
               coordinate(i), histogram_avg.first[i], histogram_avg.second[i], biasFactor[i]);
  }
  std::print(stream, "\n\n");
  */

  std::pair<double, double> idealGasChemicalPotential = averageIdealGasChemicalPotential(beta);

  std::pair<std::vector<double>, std::vector<double>> freeEnergy = averageLandauFreeEnergyHistogram(beta, partnerBias);
  std::pair<double, double> excessChemicalPotential = averageExcessChemicalPotential(beta);
  // (without samples at both ends of the lambda path there is no estimate, and no bias to add to it: the bias
  // difference alone was reported as the excess chemical potential)
  // (between two boxes: see 'writeAveragesStatistics')
  double excessChemicalPotentialBias =
      sampledAtBothEnds() ? (bias[lastBin] - bias[0]) / beta + (betweenBoxes ? isolatedMoleculeEnergy : 0.0) : 0.0;
  std::pair<double, double> totalChemicalPotential = averageTotalChemicalPotential(beta, excessChemicalPotentialBias);

  std::pair<double, double> measuredFugacity = averageFugacity(beta, excessChemicalPotentialBias);

  if (betweenBoxes)
  {
    // The lambda the two boxes of the conventional Gibbs CFCMC moves share: the difference of the excess chemical
    // potentials of the boxes, and no chemical potential or fugacity of one box (see the declaration).
    std::vector<double> blocks(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      blocks[blockIndex] = blockSampledAtBothEnds(blockIndex)
                               ? Units::EnergyToKelvin * (averagedExcessChemicalPotential(blockIndex, beta) +
                                                          excessChemicalPotentialBias)
                               : 0.0;
    }
    const std::vector<std::pair<double, std::string>> units = Units::reportedEnergyUnits();
    // (false where the bias of the other box is not known, see the text output)
    status["biasOfBothBoxesTakenOut"] = partnerBias->size() == biasFactor.size();
    status["excessChemicalPotentialDifferenceWithOtherBox"]["blocks"][std::format("[{}]", units.front().second)] =
        blocks;
    for (const auto& [factor, unit] : units)
    {
      const std::string key = std::format("[{}]", unit);
      status["excessChemicalPotentialDifferenceWithOtherBox"]["mean"][key] =
          factor * (excessChemicalPotential.first + excessChemicalPotentialBias);
      status["excessChemicalPotentialDifferenceWithOtherBox"]["confidence"][key] =
          factor * excessChemicalPotential.second;
    }
    return status;
  }

  /*
  std::print(stream, "    Lambda statistics:\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t i = 0; i < numberOfSamplePoints; ++i)
  {
    std::print(stream, "{}{:2d}-{:4f} (lambda) Free energy: {:.6e} +/- {:.6e} [K]\n", "    ", i,
               coordinate(i), conv * freeEnergy.first[i], conv * freeEnergy.second[i]);
  }
  */
  std::vector<double> excessChemicalPotentialBlocks(numberOfBlocks);
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    excessChemicalPotentialBlocks[blockIndex] =
        blockSampledAtBothEnds(blockIndex)
            ? Units::EnergyToKelvin * (averagedExcessChemicalPotential(blockIndex, beta) + excessChemicalPotentialBias)
            : 0.0;
  }

  const std::vector<std::pair<double, std::string>> energyUnits = Units::reportedEnergyUnits();
  status["excessChemicalPotential"]["blocks"][std::format("[{}]", energyUnits.front().second)] =
      excessChemicalPotentialBlocks;
  for (const auto& [factor, unit] : energyUnits)
  {
    const std::string key = std::format("[{}]", unit);
    status["excessChemicalPotential"]["mean"][key] =
        factor * (excessChemicalPotential.first + excessChemicalPotentialBias);
    status["excessChemicalPotential"]["confidence"][key] = factor * excessChemicalPotential.second;
    status["idealGasChemicalPotential"]["mean"][key] = factor * idealGasChemicalPotential.first;
    status["idealGasChemicalPotential"]["confidence"][key] = factor * idealGasChemicalPotential.second;
    // (the key was "totalGasChemicalPotential": it is the total, the excess and the ideal-gas part together, and no
    // property of a gas)
    status["totalChemicalPotential"]["mean"][key] = factor * totalChemicalPotential.first;
    status["totalChemicalPotential"]["confidence"][key] = factor * totalChemicalPotential.second;
    if (imposedChemicalPotential) status["imposedChemicalPotential"][key] = factor * imposedChemicalPotential.value();
  }
  if (imposedFugacity)
  {
    status["imposedFugacity"] = Units::PressureConversionFactor * imposedFugacity.value();
  }
  status["measuredFugacity"]["mean"] = Units::PressureConversionFactor * measuredFugacity.first;
  status["measuredFugacity"]["confidence"] = Units::PressureConversionFactor * measuredFugacity.second;

  return status;
}

nlohmann::json PropertyLambdaProbabilityHistogram::jsonDUdLambdaStatistics(
    double beta, std::optional<double> imposedChemicalPotential, std::optional<double> imposedFugacity,
    bool betweenBoxes) const
{
  nlohmann::json status;

  if (computeDUdlambda)
  {
    std::pair<std::vector<double>, std::vector<double>> dudlambda = averageDuDlambda();

    const std::string profile = std::format("dUdlambda[{}]", Units::displayedUnitOfEnergyString);
    const std::string profileError = std::format("confidenceDUdlambda[{}]", Units::displayedUnitOfEnergyString);
    for (std::size_t bin = 0; bin < numberOfSamplePoints; ++bin)
      status["bins"].push_back({{"lambda", coordinate(bin)},
                                {profile, Units::EnergyToKelvin * dudlambda.first[bin]},
                                {profileError, Units::EnergyToKelvin * dudlambda.second[bin]}});
    std::vector<double> excessChemicalPotentialBlocks(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      double blockAverage = averagedExcessChemicalPotentialDUdlambda(blockIndex, beta);
      excessChemicalPotentialBlocks[blockIndex] = Units::EnergyToKelvin * blockAverage;
    }
    std::pair<double, double> averageExcessChemicalPotentialDUDlambda = averageExcessChemicalPotentialDUdlambda(beta);
    std::pair<double, double> averageIdealGasChemicalPotentialDUDlambda = averageIdealGasChemicalPotential(beta);
    std::pair<double, double> averageTotalChemicalPotentialDUDlambda = averageTotalChemicalPotential(beta);
    std::pair<double, double> averageFugacityDUDlambda = averageFugacityDUdlambda(beta);

    if (pathIsRestricted())
    {
      status["blockingPockets"]["fractionOutside"] =
          endSamples(endSamples(0uz).restricted() ? 0uz : 1uz).openFraction();
      // (no estimate where no sample at an end is outside the pockets, see the text output: null, not zero)
      const std::string key = std::format("freeEnergy[{}]", Units::displayedUnitOfEnergyString);
      if (!endsAreOpen(endSamples(0uz), endSamples(1uz)))
        status["blockingPockets"][key] = nullptr;
      else
        status["blockingPockets"][key] = Units::EnergyToKelvin * averagedPocketFreeEnergy(beta);
    }
    // (between the two boxes of the conventional Gibbs CFCMC moves: the part of this box, and no chemical potential
    // or fugacity of one box, see 'writeDUdLambdaStatistics')
    if (betweenBoxes)
    {
      status["sharedBetweenBoxes"] = true;
      status["integralOfDUdlambdaOfThisBox"]["blocks"] = excessChemicalPotentialBlocks;
      for (const auto& [factor, unit] : Units::reportedEnergyUnits())
      {
        const std::string key = std::format("[{}]", unit);
        status["integralOfDUdlambdaOfThisBox"]["mean"][key] = factor * averageExcessChemicalPotentialDUDlambda.first;
        status["integralOfDUdlambdaOfThisBox"]["confidence"][key] =
            factor * averageExcessChemicalPotentialDUDlambda.second;
      }
      return status;
    }
    status["excessChemicalPotential"]["blocks"] = excessChemicalPotentialBlocks;
    for (const auto& [factor, unit] : Units::reportedEnergyUnits())
    {
      const std::string key = std::format("[{}]", unit);
      status["excessChemicalPotential"]["mean"][key] = factor * averageExcessChemicalPotentialDUDlambda.first;
      status["excessChemicalPotential"]["confidence"][key] = factor * averageExcessChemicalPotentialDUDlambda.second;
      status["idealChemicalPotential"]["mean"][key] = factor * averageIdealGasChemicalPotentialDUDlambda.first;
      status["idealChemicalPotential"]["confidence"][key] = factor * averageIdealGasChemicalPotentialDUDlambda.second;
      status["totalChemicalPotential"]["mean"][key] = factor * averageTotalChemicalPotentialDUDlambda.first;
      status["totalChemicalPotential"]["confidence"][key] = factor * averageTotalChemicalPotentialDUDlambda.second;
      if (imposedChemicalPotential) status["imposedChemicalPotential"][key] = factor * imposedChemicalPotential.value();
    }

    if (imposedFugacity)
    {
      status["imposedFugacity"] = Units::PressureConversionFactor * imposedFugacity.value();
    }
    status["measuredFugacity"]["mean"] = Units::PressureConversionFactor * averageFugacityDUDlambda.first;
    status["measuredFugacity"]["confidence"] = Units::PressureConversionFactor * averageFugacityDUDlambda.second;
  }

  return status;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PropertyLambdaProbabilityHistogram &p)
{
  archive << p.versionNumber;
  archive << p.numberOfBlocks;

  archive << p.numberOfSamplePoints;
  archive << p.currentBin;
  archive << p.delta;

  archive << p.WangLandauScalingFactor;

  archive << p.histogram;
  archive << p.biasFactor;

  archive << p.bookKeepingLambda;

  archive << p.density;

  archive << p.computeDUdlambda;
  archive << p.dUdlambdaGroupId;
  archive << p.bookKeepingDUdlambda;

  archive << p.occupancyCount;
  archive << p.occupancyTotal;
  archive << p.isolatedMoleculeEnergy;

  archive << p.bookKeepingEnds;
  archive << p.bookKeepingOpenEnds;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PropertyLambdaProbabilityHistogram &p)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > p.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'PropertyLambdaProbabilityHistogram' at line {} in file {}\n",
                    location.line(), location.file_name()));
  }

  archive >> p.numberOfBlocks;

  archive >> p.numberOfSamplePoints;
  archive >> p.currentBin;
  archive >> p.delta;

  archive >> p.WangLandauScalingFactor;

  archive >> p.histogram;
  archive >> p.biasFactor;

  archive >> p.bookKeepingLambda;

  archive >> p.density;

  archive >> p.computeDUdlambda;
  archive >> p.dUdlambdaGroupId;
  archive >> p.bookKeepingDUdlambda;

  archive >> p.occupancyCount;
  archive >> p.occupancyTotal;
  archive >> p.isolatedMoleculeEnergy;

  if (versionNumber >= 2)
  {
    archive >> p.bookKeepingEnds;
    archive >> p.bookKeepingOpenEnds;
  }
  else
  {
    // The fraction outside the pockets is measured on the samples from here on.
    p.bookKeepingEnds.assign(p.numberOfBlocks, std::vector<double>(2uz));
    p.bookKeepingOpenEnds.assign(p.numberOfBlocks, std::vector<std::pair<double, double>>(2uz));
  }

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PropertyLambdaProbabilityHistogram: Error in binary restart\n"));
  }
#endif

  return archive;
}
