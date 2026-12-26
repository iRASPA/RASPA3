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
                                                                        std::optional<double> imposedFugacity) const
{
  std::ostringstream stream;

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

  std::pair<std::vector<double>, std::vector<double>> freeEnergy = averageLandauFreeEnergyHistogram(beta);
  std::pair<double, double> excessChemicalPotential = averageExcessChemicalPotential(beta);
  // (without samples at both ends of the lambda path there is no estimate, and no bias to add to it: the bias
  // difference alone was reported as the excess chemical potential)
  double excessChemicalPotentialBias = sampledAtBothEnds() ? (biasFactor[lastBin] - biasFactor[0]) / beta : 0.0;
  std::pair<double, double> totalChemicalPotential = averageTotalChemicalPotential(beta, excessChemicalPotentialBias);

  std::pair<double, double> measuredFugacity = averageFugacity(beta, excessChemicalPotentialBias);

  std::print(stream, "    Lambda statistics:\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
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
      std::print(stream, "    Excess chemical potential: (ln(P(lambda=1))-ln(P(lambda=0)))/Beta\n");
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
      std::print(stream, "    Excess chemical potential: (ln(P(lambda=1))-ln(P(lambda=0)))\n");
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
                                                                         std::optional<double> imposedFugacity) const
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
      std::print(stream, "{}{:2d}-{:5f} (lambda) <dU/dlambda>: {: .6e} +/- {:.6e} [K/-]\n", "    ", binIndex,
                 coordinate(binIndex), conv * dudlambda.first[binIndex],
                 conv * dudlambda.second[binIndex]);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::print(stream, "    Excess chemical potential: integral du/dlambda over lambda (Simpson's rule)\n");
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      double blockAverage = averagedExcessChemicalPotentialDUdlambda(blockIndex);
      std::print(stream, "        Block[ {:2d}] {}\n", blockIndex, Units::EnergyToKelvin * blockAverage);
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::pair<double, double> averageExcessChemicalPotentialDUDlambda = averageExcessChemicalPotentialDUdlambda();
    std::pair<double, double> averageIdealGasChemicalPotentialDUDlambda = averageIdealGasChemicalPotential(beta);
    std::pair<double, double> averageTotalChemicalPotentialDUDlambda = averageTotalChemicalPotential(beta);
    std::pair<double, double> averageFugacityDUDlambda = averageFugacityDUdlambda(beta);
    std::print(stream, "    Excess chemical potential:   {: .6e} +/- {: .6e} [K]\n",
               Units::EnergyToKelvin * averageExcessChemicalPotentialDUDlambda.first,
               Units::EnergyToKelvin * averageExcessChemicalPotentialDUDlambda.second);
    std::print(stream, "    Ideal chemical potential:    {: .6e} +/- {: .6e} [K]\n",
               Units::EnergyToKelvin * averageIdealGasChemicalPotentialDUDlambda.first,
               Units::EnergyToKelvin * averageIdealGasChemicalPotentialDUDlambda.second);
    std::print(stream, "    Total chemical potential:    {: .6e} +/- {: .6e} [K]\n",
               Units::EnergyToKelvin * averageTotalChemicalPotentialDUDlambda.first,
               Units::EnergyToKelvin * averageTotalChemicalPotentialDUDlambda.second);

    if (imposedChemicalPotential)
    {
      std::print(stream, "    Imposed chemical potential:  {: .6e} [K]\n",
                 Units::EnergyToKelvin * imposedChemicalPotential.value());
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    std::print(stream, "    Excess chemical potential:   {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * averageExcessChemicalPotentialDUDlambda.first,
               Units::EnergyToKJPerMol * averageExcessChemicalPotentialDUDlambda.second);
    std::print(stream, "    Ideal chemical potential:    {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * averageIdealGasChemicalPotentialDUDlambda.first,
               Units::EnergyToKJPerMol * averageIdealGasChemicalPotentialDUDlambda.second);
    std::print(stream, "    Total chemical potential:    {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * averageTotalChemicalPotentialDUDlambda.first,
               Units::EnergyToKJPerMol * averageTotalChemicalPotentialDUDlambda.second);
    if (imposedChemicalPotential)
    {
      std::print(stream, "    Imposed chemical potential:  {: .6e} [kJ/mol]\n",
                 Units::EnergyToKJPerMol * imposedChemicalPotential.value());
    }
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    if (imposedFugacity)
    {
      std::print(stream, "    Imposed fugacity:            {: .6e} [Pa]\n",
                 Units::PressureConversionFactor * imposedFugacity.value());
    }
    std::print(stream, "    Measured fugacity:           {: .6e} +/- {: .6e} [Pa]\n",
               Units::PressureConversionFactor * averageFugacityDUDlambda.first,
               Units::PressureConversionFactor * averageFugacityDUDlambda.second);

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
  std::ifstream stream(path, std::ios::in);

  if (!std::filesystem::exists(path))
  {
    throw std::runtime_error(std::format("[Input reader]: File '{}' not found\n", path.string()));
  }

  std::ifstream input(path);

  nlohmann::basic_json<nlohmann::raspa_map> parsed_lambda_bias_data{};

  parsed_lambda_bias_data = nlohmann::json::parse(input);

  if (parsed_lambda_bias_data.contains("bias") && parsed_lambda_bias_data["bias"].is_array())
  {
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
}

nlohmann::json PropertyLambdaProbabilityHistogram::jsonAveragesStatistics(
    double beta, std::optional<double> imposedChemicalPotential, std::optional<double> imposedFugacity) const
{
  nlohmann::json status;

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

  std::pair<std::vector<double>, std::vector<double>> freeEnergy = averageLandauFreeEnergyHistogram(beta);
  std::pair<double, double> excessChemicalPotential = averageExcessChemicalPotential(beta);
  // (without samples at both ends of the lambda path there is no estimate, and no bias to add to it: the bias
  // difference alone was reported as the excess chemical potential)
  double excessChemicalPotentialBias = sampledAtBothEnds() ? (biasFactor[lastBin] - biasFactor[0]) / beta : 0.0;
  std::pair<double, double> totalChemicalPotential = averageTotalChemicalPotential(beta, excessChemicalPotentialBias);

  std::pair<double, double> measuredFugacity = averageFugacity(beta, excessChemicalPotentialBias);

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

  status["excessChemicalPotential"]["blocks"]["[K]"] = excessChemicalPotentialBlocks;
  status["excessChemicalPotential"]["mean"]["[K]"] =
      Units::EnergyToKelvin * (excessChemicalPotential.first + excessChemicalPotentialBias);
  status["excessChemicalPotential"]["confidence"]["[K]"] = Units::EnergyToKelvin * excessChemicalPotential.second;
  status["idealGasChemicalPotential"]["mean"]["[K]"] = Units::EnergyToKelvin * idealGasChemicalPotential.first;
  status["idealGasChemicalPotential"]["confidence"]["[K]"] = Units::EnergyToKelvin * idealGasChemicalPotential.second;
  // (the key was "totalGasChemicalPotential": it is the total, the excess and the ideal-gas part together, and no
  // property of a gas)
  status["totalChemicalPotential"]["mean"]["[K]"] = Units::EnergyToKelvin * totalChemicalPotential.first;
  status["totalChemicalPotential"]["confidence"]["[K]"] = Units::EnergyToKelvin * totalChemicalPotential.second;

  status["excessChemicalPotential"]["mean"]["[kJ/mol]"] =
      Units::EnergyToKJPerMol * (excessChemicalPotential.first + excessChemicalPotentialBias);
  status["excessChemicalPotential"]["confidence"]["[kJ/mol]"] =
      Units::EnergyToKJPerMol * excessChemicalPotential.second;
  status["idealGasChemicalPotential"]["mean"]["[kJ/mol]"] = Units::EnergyToKJPerMol * idealGasChemicalPotential.first;
  status["idealGasChemicalPotential"]["confidence"]["[kJ/mol]"] =
      Units::EnergyToKJPerMol * idealGasChemicalPotential.second;
  status["totalChemicalPotential"]["mean"]["[kJ/mol]"] = Units::EnergyToKJPerMol * totalChemicalPotential.first;
  status["totalChemicalPotential"]["confidence"]["[kJ/mol]"] =
      Units::EnergyToKJPerMol * totalChemicalPotential.second;

  if (imposedChemicalPotential)
  {
    status["imposedChemicalPotential"]["[K]"] = Units::EnergyToKelvin * imposedChemicalPotential.value();
    status["imposedChemicalPotential"]["[kJ/mol]"] = Units::EnergyToKJPerMol * imposedChemicalPotential.value();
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
    double beta, std::optional<double> imposedChemicalPotential, std::optional<double> imposedFugacity) const
{
  nlohmann::json status;

  if (computeDUdlambda)
  {
    std::pair<std::vector<double>, std::vector<double>> dudlambda = averageDuDlambda();

    for (std::size_t bin = 0; bin < numberOfSamplePoints; ++bin)
      status["bins"].push_back({{"lambda", coordinate(bin)}, {"dUdlambda[K]", Units::EnergyToKelvin * dudlambda.first[bin]},
                                {"confidenceDUdlambda[K]", Units::EnergyToKelvin * dudlambda.second[bin]}});
    std::vector<double> excessChemicalPotentialBlocks(numberOfBlocks);
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      double blockAverage = averagedExcessChemicalPotentialDUdlambda(blockIndex);
      excessChemicalPotentialBlocks[blockIndex] = Units::EnergyToKelvin * blockAverage;
    }
    std::pair<double, double> averageExcessChemicalPotentialDUDlambda = averageExcessChemicalPotentialDUdlambda();
    std::pair<double, double> averageIdealGasChemicalPotentialDUDlambda = averageIdealGasChemicalPotential(beta);
    std::pair<double, double> averageTotalChemicalPotentialDUDlambda = averageTotalChemicalPotential(beta);
    std::pair<double, double> averageFugacityDUDlambda = averageFugacityDUdlambda(beta);

    status["excessChemicalPotential"]["blocks"] = excessChemicalPotentialBlocks;
    status["excessChemicalPotential"]["mean"]["[K]"] =
        Units::EnergyToKelvin * averageExcessChemicalPotentialDUDlambda.first;
    status["excessChemicalPotential"]["confidence"]["[K]"] =
        Units::EnergyToKelvin * averageExcessChemicalPotentialDUDlambda.second;
    status["idealChemicalPotential"]["mean"]["[K]"] =
        Units::EnergyToKelvin * averageIdealGasChemicalPotentialDUDlambda.first;
    status["idealChemicalPotential"]["confidence"]["[K]"] =
        Units::EnergyToKelvin * averageIdealGasChemicalPotentialDUDlambda.second;
    status["totalChemicalPotential"]["mean"]["[K]"] =
        Units::EnergyToKelvin * averageTotalChemicalPotentialDUDlambda.first;
    status["totalChemicalPotential"]["confidence"]["[K]"] =
        Units::EnergyToKelvin * averageTotalChemicalPotentialDUDlambda.second;

    status["excessChemicalPotential"]["mean"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageExcessChemicalPotentialDUDlambda.first;
    status["excessChemicalPotential"]["confidence"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageExcessChemicalPotentialDUDlambda.second;
    status["idealChemicalPotential"]["mean"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageIdealGasChemicalPotentialDUDlambda.first;
    status["idealChemicalPotential"]["confidence"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageIdealGasChemicalPotentialDUDlambda.second;
    status["totalChemicalPotential"]["mean"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageTotalChemicalPotentialDUDlambda.first;
    status["totalChemicalPotential"]["confidence"]["[kJ/mol]"] =
        Units::EnergyToKJPerMol * averageTotalChemicalPotentialDUDlambda.second;

    if (imposedChemicalPotential)
    {
      status["imposedChemicalPotential"]["[K]"] = Units::EnergyToKelvin * imposedChemicalPotential.value();
      status["imposedChemicalPotential"]["[kJ/mol]"] = Units::EnergyToKJPerMol * imposedChemicalPotential.value();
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
