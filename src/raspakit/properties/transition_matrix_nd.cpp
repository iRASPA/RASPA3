module;

module transition_matrix_nd;

import std;

import finite_value;
import archive;
import double3;

std::vector<std::size_t> TransitionMatrixMultidimensional::unravelIndex(std::size_t state) const
{
  if (state >= totalNumberOfStates)
  {
    throw std::runtime_error("Error: histogram bias state index exceeds bounds\n");
  }

  std::vector<std::size_t> indices(numberOfComponents, 0);
  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    indices[i] = (state / strides[i]) % numberOfStates[i];
  }

  return indices;
}

std::size_t TransitionMatrixMultidimensional::collectionRow(const std::vector<std::size_t> &particleNumbers) const
{
  std::size_t row = 0;
  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    const std::size_t n = particleNumbers.at(componentIds[i]);
    if (n < minMacrostate[i] || n > maxMacrostate[i])
      throw std::out_of_range("Population is outside the joint TMMC window");
    row += (n - minMacrostate[i]) * strides[i];
  }
  return row;
}

std::size_t TransitionMatrixMultidimensional::getLocalIndex(const std::size_t selectedComponent) const
{
  for (std::size_t comp = 0; comp < numberOfComponents; ++comp)
  {
    if (componentIds[comp] == selectedComponent) return comp;
  }
  return numberOfComponents;  // An untracked component leaves the tracked particle numbers unchanged.
}

void TransitionMatrixMultidimensional::updateMatrix(double3 Pacc, std::size_t oldRow, std::size_t selectedComponent)
{
  auto finite = [](double value) { return isFiniteValue(value) && value > -1.0e300 && value < 1.0e300; };
  if (!finite(Pacc.x) || !finite(Pacc.y) || !finite(Pacc.z))
  {
    auto overflowed = [](double value)
    {
      if (isFiniteValue(value)) return value >= 1.0e300;
      volatile std::uint64_t stored = std::bit_cast<std::uint64_t>(value);
      return stored == 0x7ff0000000000000ull;
    };
    // A record with an entry that is no number is dropped whatever the others are, as in the matrix of one
    // particle number ('recordedAcceptance'). Without this an overflowed deletion or insertion next to a stay
    // that is no number went on as an accepted proposal: (inf, NaN, 0) was counted as (1, 0, 0).
    if (isNotANumber(Pacc.x) || isNotANumber(Pacc.y) || isNotANumber(Pacc.z)) return;
    if (!overflowed(Pacc.x) && !overflowed(Pacc.z)) return;
    Pacc = double3(overflowed(Pacc.x) ? 1.0 : 0.0, 0.0, overflowed(Pacc.z) ? 1.0 : 0.0);
  }
  numberOfUpdates++;
  Pacc.clamp(0.0, 1.0);

  std::size_t index = numberOfDirections * oldRow;
  std::size_t localComponentIndex = getLocalIndex(selectedComponent);

  if (localComponentIndex == numberOfComponents)
  {
    cmatrix[index] += 1.0;
    return;
  }
  cmatrix[index] += Pacc.y;
  cmatrix[index + 2 * localComponentIndex + 1] += Pacc.x;
  cmatrix[index + 2 * localComponentIndex + 2] += Pacc.z;
}

void TransitionMatrixMultidimensional::recordEndpoint(std::size_t axis, std::size_t coordinate)
{
  const auto extent = numberOfStates[axis];
  if (extent <= 1 || (coordinate != 0 && coordinate != extent - 1)) return;
  if (lastEndpoint[axis] != extent && lastEndpoint[axis] != coordinate) ++traversals[axis];
  lastEndpoint[axis] = coordinate;
}

void TransitionMatrixMultidimensional::beginCrossings(const std::vector<std::size_t> &population, std::size_t cycles,
                                                      std::size_t steps)
{
  if (!trackCrossings) return;
  if (numberOfComponents != 2 || !steps || !cycles || cycles > std::numeric_limits<std::size_t>::max() / steps)
    throw std::invalid_argument("Crossing diagnostics require a fixed nonempty binary production run");
  plannedSteps = cycles * steps;
  startRow = lastRow = collectionRow(population);
  traversals = {};
  lastEndpoint = {numberOfStates[0], numberOfStates[1]};
  recordEndpoint(0, startRow / strides[0]);
  recordEndpoint(1, startRow % strides[0]);
  pathSteps = dwell = maxDwell = 0;
  travel.clear();
  std::filesystem::create_directories("tmmc");
  std::ofstream path("tmmc/travel.tmp");
  path.exceptions(std::ios::failbit | std::ios::badbit);
  path << "step,from_state,to_state\n";
  path.close();
  halfEnergy = {};
  departed.assign(totalNumberOfStates, {});
  earlyVisits.assign(totalNumberOfStates, 0);
}

// Bound event storage during production without adding a stream to this copyable matrix.
void TransitionMatrixMultidimensional::flushTravel()
{
  if (travel.empty()) return;
  std::ofstream path("tmmc/travel.tmp", std::ios::app);
  path.exceptions(std::ios::failbit | std::ios::badbit);
  for (const auto &event : travel) std::print(path, "{},{},{}\n", event[0], event[1], event[2]);
  path.close();
  travel.clear();
}

void TransitionMatrixMultidimensional::writeCrossings()
{
  if (!trackCrossings) return;
  if (pathSteps != plannedSteps) throw std::runtime_error("Joint path and production budget disagree");
  const std::filesystem::path folder{"tmmc"};
  std::filesystem::create_directories(folder);
  std::ofstream out(folder / "crossings.tmp");
  out.exceptions(std::ios::failbit | std::ios::badbit);
  std::print(out, "# start={},end={},steps={},max_residence={},traversals0={},traversals1={}\n", startRow, lastRow,
             pathSteps, maxDwell, traversals[0], traversals[1]);
  std::print(out, "# energy_sums_internal={:.17g},{:.17g}\n", halfEnergy[0], halfEnergy[1]);
  std::print(out, "state,n0,n1,out0minus,out0plus,out1minus,out1plus,first_half,second_half\n");
  for (std::size_t k = 0; k < totalNumberOfStates; ++k)
  {
    const auto &q = departed[k];
    std::print(out, "{},{},{},{},{},{},{},{},{}\n", k, minMacrostate[0] + k / strides[0],
               minMacrostate[1] + k % strides[0], q[0], q[1], q[2], q[3], earlyVisits[k],
               overallHistogram[k] - earlyVisits[k]);
  }
  out.close();
  std::filesystem::rename(folder / "crossings.tmp", folder / "crossings.csv");
  flushTravel();
  std::filesystem::rename(folder / "travel.tmp", folder / "travel.csv");
}

void TransitionMatrixMultidimensional::updateHistogram(const std::vector<std::size_t> &particleNumbers,
                                                       double potentialEnergy)
{
  std::size_t index = collectionRow(particleNumbers);

  if (trackCrossings && !equilibration)
  {
    if (pathSteps >= plannedSteps) throw std::runtime_error("Unexpected additional joint sample");
    if (pathSteps < plannedSteps / 2) ++earlyVisits[index];
    halfEnergy[pathSteps < plannedSteps / 2 ? 0 : 1] += potentialEnergy;
    if (index != lastRow)
    {
      const bool up = index > lastRow;
      const auto diff = up ? index - lastRow : lastRow - index;
      const bool axis0 = index / strides[0] != lastRow / strides[0];
      if (diff != (axis0 ? strides[0] : 1uz)) throw std::runtime_error("Non-neighbor binary step");
      travel.push_back({pathSteps + 1, lastRow, index});
      if (travel.size() >= 4096) flushTravel();
      ++departed[lastRow][(axis0 ? 0uz : 2uz) + (up ? 1uz : 0uz)];
      recordEndpoint(axis0 ? 0uz : 1uz, axis0 ? index / strides[0] : index % strides[0]);
      dwell = 0;
    }
    lastRow = index;
    ++pathSteps;
    maxDwell = std::max(maxDwell, ++dwell);
  }
  histogram[index]++;
  overallHistogram[index]++;
  sumPotentialEnergy[index] += potentialEnergy;
}

double TransitionMatrixMultidimensional::biasFactor(const std::vector<std::size_t> &particleNumbers,
                                                    std::size_t selectedComponent, bool insert)
{
  const std::size_t axis = getLocalIndex(selectedComponent);
  if (axis == numberOfComponents) return 1.0;
  const std::size_t n = particleNumbers[selectedComponent];
  if (insert ? n >= maxMacrostate[axis] : n <= minMacrostate[axis]) return 0.0;
  if (!useBias) return 1.0;
  const std::size_t originalIndex = collectionRow(particleNumbers);
  const std::size_t newIndex = insert ? originalIndex + strides[axis] : originalIndex - strides[axis];
  // Clamped as in the matrix of one particle number ('TransitionMatrix::biasFactor'), so that the factor is
  // neither an infinity nor zero. The updates of the bias hold its differences to 'maxBias' (thirty unless a
  // program sets it), where the clamp changes nothing; a larger 'maxBias' or a bias that a program fills in can
  // exceed what exp() takes. An infinite factor times an acceptance is an infinity, which -ffast-math does not
  // compare, and a factor of zero is the sign of a refused move: 'MC_Moves::acceptedWithBias' counts on a factor
  // of at least exp(-500) for a move that is allowed.
  double TMMCBias = std::clamp(bias[newIndex] - bias[originalIndex], -500.0, 500.0);
  return std::exp(TMMCBias);
}

namespace
{
// Keep the sentinel finite for builds with fast-math enabled.
constexpr double logZero = -1e300;

void normalizeLnPi(std::vector<double>& lnpi)
{
  if (lnpi.empty()) return;
  const double largest = *std::max_element(lnpi.begin(), lnpi.end());
  if (largest == logZero) return;

  double sum = 0.0;
  for (double value : lnpi) sum += std::exp(value - largest);
  const double logNormalization = largest + std::log(sum);
  for (double& value : lnpi)
  {
    if (value != logZero) value -= logNormalization;
  }
}
}  // namespace

void TransitionMatrixMultidimensional::beginAxisLearning(bool rezeroAll)
{
  // Initialization also calls updateHistogram(). Clear the interval histogram before
  // equilibration so initialization visits never leak into the first bias update.
  std::fill(histogram.begin(), histogram.end(), 0);
  if (!learningRounds && !rezeroAll) return;
  std::fill(overallHistogram.begin(), overallHistogram.end(), 0);
  std::fill(sumPotentialEnergy.begin(), sumPotentialEnergy.end(), 0.);
  std::fill(cmatrix.begin(), cmatrix.end(), 0.);
  numberOfUpdates = numberOfComputes = 0;
  if (rezeroAll)
  {
    std::fill(bias.begin(), bias.end(), 0.);
    std::fill(lnpi.begin(), lnpi.end(), 0.);
  }
}

void TransitionMatrixMultidimensional::updateAxisBias(std::size_t round)
{
  if (round > learningRounds)
  {
    // Keep participating in the same shared-walker barrier while relaxing
    // under the final weights. No learning samples enter production.
    std::fill(histogram.begin(), histogram.end(), 0);
    return;
  }
  if (round != numberOfComputes + 1) throw std::runtime_error("Missing marginal update interval");
  for (std::size_t k = 0; k < 2; ++k)
  {
    if (axisBias[k].empty()) axisBias[k].resize(numberOfStates[k], 0.);
    axisCounts[k].assign(numberOfStates[k], 0);
  }
  std::size_t total = 0;
  for (std::size_t i = 0; i < totalNumberOfStates; ++i)
  {
    const auto n = histogram[i];
    axisCounts[0][i / strides[0]] += n;
    axisCounts[1][i % strides[0]] += n;
    total += n;
  }
  if (!total) throw std::runtime_error("Empty marginal update interval");
  const double fraction = learningRounds == 1 ? 0. : double(round - 1) / double(learningRounds - 1);
  for (std::size_t k = 0; k < 2; ++k)
  {
    auto &b = axisBias[k];
    const auto &counts = axisCounts[k];
    const double gain = initialGain[k] * std::pow(finalGain[k] / initialGain[k], fraction);
    // Subtract the observed occupancy fraction. A constant uniform target
    // cancels in the gauge shift. Relative gains do not depend on walker count.
    for (std::size_t a = 0; a < b.size(); ++a) b[a] -= gain * (double(counts[a]) / double(total));
    // Greatest slope-limited minorant, in linear time. This prevents a
    // scarcely visited count from becoming a very deep isolated trap.
    const double limit = slopeLimit[k];
    for (std::size_t a = 1; a < b.size(); ++a) b[a] = std::min(b[a], b[a - 1] + limit);
    for (std::size_t a = b.size() - 1; a > 0; --a) b[a - 1] = std::min(b[a - 1], b[a] + limit);
    const double offset = *std::min_element(b.begin(), b.end());
    for (auto &x : b) x -= offset;
  }
  for (std::size_t i = 0; i < totalNumberOfStates; ++i)
    bias[i] = std::min(maxBias, axisBias[0][i / strides[0]] + axisBias[1][i % strides[0]]);
  ++numberOfComputes;
  std::fill(histogram.begin(), histogram.end(), 0);
}

void TransitionMatrixMultidimensional::adjustBias(std::size_t currentCycle)
{
  if (!equilibration || currentCycle == 0 || currentCycle % sampleTMMCEvery != 0) return;
  // Without a bias the interval histogram is still exchanged between synchronized walkers (and summed by the
  // coordinator). Start each interval from zero, or the summed counts grow geometrically and wrap around.
  if (!useBias)
  {
    std::fill(histogram.begin(), histogram.end(), 0);
    return;
  }

  if (learningRounds)
  {
    updateAxisBias(currentCycle / sampleTMMCEvery);
    return;
  }
  numberOfComputes++;

  for (std::size_t state = 0; state < totalNumberOfStates; ++state)
  {
    double count = static_cast<double>(histogram[state]);
    if (count <= 0.0) count = 1.0;

    lnpi[state] = std::log(count) - bias[state];
  }

  normalizeLnPi(lnpi);
  for (std::size_t i = 0; i < totalNumberOfStates; ++i) bias[i] = (1.0 - gamma) * bias[i] - gamma * lnpi[i];
  // Only differences of the bias affect an exchange, and the cap is on those: on how far a state may be lifted
  // above the least lifted one. The normalized ln pi is below nought everywhere, by the logarithm of the sum over
  // the states at its largest, so that the bias of every state carries a common offset above nought (up to the
  // logarithm of the number of states for a flat histogram, and more for a bias that came from elsewhere).
  // Without 'centerBias' the cap was held against the bias with that offset still in it: the range between the
  // least and the most lifted state was 'maxBias' less the offset, and the rare states met the ceiling that much
  // too early. The cap is now counted from the lowest bias in both cases.
  const double floor = *std::min_element(bias.begin(), bias.end());
  if (centerBias)
  {
    // Remove the common offset as well, so that repeated normalizations do not carry it along.
    for (auto &b : bias) b = std::min(maxBias, b - floor);
  }
  else
  {
    // (the offset stays in the numbers, which are those of before wherever nothing is capped: the files and the
    // restart of a run keep their gauge)
    for (auto &b : bias) b = std::min(floor + maxBias, b);
  }

  std::fill(histogram.begin(), histogram.end(), 0);
}

void TransitionMatrixMultidimensional::startProduction()
{
  if (learningRounds && numberOfComputes != learningRounds)
    throw std::runtime_error("Incomplete marginal adaptation before production");
  // Physical collection, visits and energy averages in the production file must share a baseline.
  std::fill(cmatrix.begin(), cmatrix.end(), 0.0);
  numberOfUpdates = 0;
  std::fill(histogram.begin(), histogram.end(), 0);
  std::fill(overallHistogram.begin(), overallHistogram.end(), 0);
  std::fill(sumPotentialEnergy.begin(), sumPotentialEnergy.end(), 0.0);
  equilibration = false;
  std::fill(lnpi.begin(), lnpi.end(), logZero);
}

void TransitionMatrixMultidimensional::recomputeProductionLnPi()
{
  // Use cumulative production counts. The pseudocounts used to guide exploration would
  // assign probability to states never visited during production.
  for (std::size_t state = 0; state < totalNumberOfStates; ++state)
  {
    lnpi[state] = logZero;
    if (overallHistogram[state] == 0) continue;
    lnpi[state] = std::log(static_cast<double>(overallHistogram[state])) - (useBias ? bias[state] : 0.0);
  }
  normalizeLnPi(lnpi);
}

void TransitionMatrixMultidimensional::writeStatistics(const std::string &filename) const
{
  const std::filesystem::path path(filename);
  if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
  std::ofstream textTMMCFile(path);
  if (!textTMMCFile) throw std::runtime_error("Cannot open TMMC statistics: " + filename);

  std::print(textTMMCFile, "# performed: {} steps\n", numberOfUpdates);
  std::print(textTMMCFile, "# bias updated: {} times\n", numberOfComputes);
  std::print(textTMMCFile, "# equilibration: {}\n", equilibration);
  std::print(textTMMCFile, "# max_bias: {}\n", maxBias);

  for (std::size_t comp = 0; comp < numberOfComponents; comp++)
  {
    std::print(textTMMCFile, "# axis {} component id: {}\n", comp, componentIds[comp]);
    std::print(textTMMCFile, "# minimum macrostate comp {}: {}\n", comp, minMacrostate[comp]);
    std::print(textTMMCFile, "# maximum macrostate comp {}: {}\n", comp, maxMacrostate[comp]);
  }

  std::size_t columnNumber = 1;
  std::print(textTMMCFile, "# column {}: State\n", columnNumber++);
  for (std::size_t comp = 0; comp < numberOfComponents; comp++)
  {
    std::print(textTMMCFile, "# column {}: N_{}\n", columnNumber++, comp);
  }
  std::print(textTMMCFile, "# column {}: CM\n", columnNumber++);
  for (std::size_t comp = 0; comp < numberOfComponents; comp++)
  {
    std::print(textTMMCFile, "# column {}: CM_{}^-\n", columnNumber++, comp);
    std::print(textTMMCFile, "# column {}: CM_{}^+\n", columnNumber++, comp);
  }
  std::print(textTMMCFile, "# column {}: bias\n", columnNumber++);
  std::print(textTMMCFile, "# column {}: lnpi\n", columnNumber++);
  std::print(textTMMCFile, "# column {}: histogram_overall\n", columnNumber++);
  std::print(textTMMCFile, "# column {}: average_potential_energy\n", columnNumber++);

  for (std::size_t state = 0; state < totalNumberOfStates; ++state)
  {
    std::vector<std::size_t> indices = unravelIndex(state);
    std::print(textTMMCFile, "{} ", state);
    for (std::size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      std::print(textTMMCFile, "{} ", minMacrostate[comp] + indices[comp]);
    }

    // The collection matrix is stored as one contiguous block per state:
    // [stay, comp0-, comp0+, comp1-, comp1+, ...].
    std::print(textTMMCFile, "{} ", cmatrix[state * numberOfDirections]);
    for (std::size_t comp = 0; comp < numberOfComponents; ++comp)
    {
      std::print(textTMMCFile, "{} ", cmatrix[state * numberOfDirections + 2 * comp + 1]);
      std::print(textTMMCFile, "{} ", cmatrix[state * numberOfDirections + 2 * comp + 2]);
    }

    double averagePotentialEnergy = 0.0;
    if (overallHistogram[state] > 0)
    {
      averagePotentialEnergy = sumPotentialEnergy[state] / static_cast<double>(overallHistogram[state]);
    }

    std::print(textTMMCFile, "{} {} {} {}\n", bias[state], lnpi[state], overallHistogram[state],
               averagePotentialEnergy);
  }
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const TransitionMatrixMultidimensional &m)
{
  archive << m.versionNumber;

  archive << m.cmatrix;
  archive << m.bias;
  archive << m.lnpi;
  archive << m.histogram;
  archive << m.overallHistogram;
  archive << m.sumPotentialEnergy;

  archive << m.minMacrostate;
  archive << m.maxMacrostate;
  archive << m.componentIds;
  archive << m.numberOfStates;
  archive << m.strides;

  archive << m.numberOfComponents;
  archive << m.numberOfDirections;
  archive << m.totalNumberOfStates;

  archive << m.sampleTMMCEvery;
  archive << m.writeTMMCEvery;
  archive << m.useBias;
  archive << m.equilibration;
  archive << m.maxBias;
  archive << m.gamma;

  archive << m.numberOfUpdates;
  archive << m.numberOfComputes;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, TransitionMatrixMultidimensional &m)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > m.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'TransitionMatrixMultidimensional' at line {} in file {}\n",
                    location.line(), location.file_name()));
  }

  archive >> m.cmatrix;
  archive >> m.bias;
  archive >> m.lnpi;
  archive >> m.histogram;
  archive >> m.overallHistogram;
  archive >> m.sumPotentialEnergy;

  archive >> m.minMacrostate;
  archive >> m.maxMacrostate;
  archive >> m.componentIds;
  archive >> m.numberOfStates;
  archive >> m.strides;

  archive >> m.numberOfComponents;
  archive >> m.numberOfDirections;
  archive >> m.totalNumberOfStates;

  archive >> m.sampleTMMCEvery;
  archive >> m.writeTMMCEvery;
  archive >> m.useBias;
  archive >> m.equilibration;
  archive >> m.maxBias;
  archive >> m.gamma;

  archive >> m.numberOfUpdates;
  archive >> m.numberOfComputes;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("TransitionMatrixMultidimensional: Error in binary restart\n"));
  }
#endif
  return archive;
}
