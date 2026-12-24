module;

module mc_moves_cputime;

import std;

import double3;
import stringutils;
import archive;
import json;
import mc_moves_move_types;

static const std::string& timingLabel(std::size_t move, Move::Timing timing)
{
  static const std::string polarization = "Polarization";
  if (timing == Move::Timing::Polarization && move != std::to_underlying(Move::Types::SwapCFCMC) &&
      move != std::to_underlying(Move::Types::SwapCBCFCMC))
    return polarization;
  return Move::timingNames[std::to_underlying(timing)];
}

MCMoveCpuTime::MCMoveCpuTime() {}

void MCMoveCpuTime::clearTimingStatistics()
{
  for (TimingRow& moveTimings : timingMap)
  {
    moveTimings.fill(std::chrono::duration<double>::zero());
  }
  propertySampling = std::chrono::duration<double>::zero();
  energyPressureComputation = std::chrono::duration<double>::zero();
  pressureFrameworkTime = std::chrono::duration<double>::zero();
  pressureIntermolecularTime = std::chrono::duration<double>::zero();
  pressureEwaldTime = std::chrono::duration<double>::zero();
  pressureTailTime = std::chrono::duration<double>::zero();
  pressureRestTime = std::chrono::duration<double>::zero();
}

const std::string MCMoveCpuTime::writeMCMoveCPUTimeStatistics() const
{
  std::ostringstream stream;

  for (const Move::Types& moveType : systemMoves)
  {
    const TimingRow& moveTimings = timingMap.at(std::to_underlying(moveType));
    if (moveTimings[std::to_underlying(Move::Timing::Total)] > std::chrono::duration<double>::zero())
    {
      std::print(stream, "\n");
      std::print(stream, "{:<32} {:14f} [s]\n", Move::moveNames[std::to_underlying(moveType)],
                 moveTimings[std::to_underlying(Move::Timing::Total)].count());
      for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(moveType)])
      {
        std::print(stream, "    {:<28s} {:14f} [s]\n", timingLabel(std::to_underlying(moveType), timing),
                   moveTimings[std::to_underlying(timing)].count());
      }
    }
  }

  for (const Move::Types& moveType : crossSystemMoves)
  {
    const TimingRow& moveTimings = timingMap.at(std::to_underlying(moveType));
    if (moveTimings[std::to_underlying(Move::Timing::Total)] > std::chrono::duration<double>::zero())
    {
      std::print(stream, "\n");
      std::print(stream, "{:<31} {:14f} [s]\n", Move::moveNames[std::to_underlying(moveType)],
                 moveTimings[std::to_underlying(Move::Timing::Total)].count());
      for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(moveType)])
      {
        std::print(stream, "    {:<27s} {:14f} [s]\n", timingLabel(std::to_underlying(moveType), timing),
                   moveTimings[std::to_underlying(timing)].count());
      }
    }
  }

  // the reactions are moves of the system (their times are booked on it, not on a component): left out here, they were
  // reported nowhere
  for (const Move::Types& moveType : groupMoves)
  {
    const TimingRow& moveTimings = timingMap.at(std::to_underlying(moveType));
    if (moveTimings[std::to_underlying(Move::Timing::Total)] > std::chrono::duration<double>::zero())
    {
      std::print(stream, "\n");
      std::print(stream, "{:<32} {:14f} [s]\n", Move::moveNames[std::to_underlying(moveType)],
                 moveTimings[std::to_underlying(Move::Timing::Total)].count());
      for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(moveType)])
      {
        std::print(stream, "    {:<28s} {:14f} [s]\n", timingLabel(std::to_underlying(moveType), timing),
                   moveTimings[std::to_underlying(timing)].count());
      }
    }
  }

  std::print(stream, "\n");
  std::print(stream, "Property sampling               {:14f} [s]\n", propertySampling.count());
  std::print(stream, "Energy/pressure sampling:       {:14f} [s]\n", energyPressureComputation.count());
  std::print(stream, "\n\n");

  return stream.str();
}

const std::string MCMoveCpuTime::writeMCMoveCPUTimeStatistics(std::size_t componentId,
                                                              const std::string& componentName) const
{
  std::ostringstream stream;
  std::print(stream, "Component {} {}\n", componentId, componentName);
  for (const Move::Types& moveType : componentMoves)
  {
    const TimingRow& moveTimings = timingMap.at(std::to_underlying(moveType));
    double total = moveTimings[std::to_underlying(Move::Timing::Total)].count();
    if (total > 0.0)
    {
      std::print(stream, "\n");
      std::print(stream, "{:<31} {:14f} [s]\n", Move::moveNames[std::to_underlying(moveType)], total);
      for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(moveType)])
      {
        const std::string& timingName = timingLabel(std::to_underlying(moveType), timing);
        std::print(stream, "    {:<27s} {:14f} [s]\n", timingName, moveTimings[std::to_underlying(timing)].count());

        // skip subtracting keys "...-Total" for overhead (they are summed qts)
        if (timingName.find("Total") == std::string::npos)
        {
          total -= moveTimings[std::to_underlying(timing)].count();
        }
      }
      std::print(stream, "    {:<27s} {:14f} [s]\n", "Overhead", total);
    }
  }
  std::print(stream, "\n\n");
  return stream.str();
}

const std::string MCMoveCpuTime::writeMCMoveCPUTimeStatistics(std::chrono::duration<double> totalSimulation) const
{
  std::ostringstream stream;
  for (std::size_t i = 0; i != timingMap.size(); ++i)
  {
    double total = timingMap[i][std::to_underlying(Move::Timing::Total)].count();
    if (total > 0.0)
    {
      std::print(stream, "\n");
      std::print(stream, "{:<31} {:14f} [s]\n", Move::moveNames[i], total);
      for (const Move::Timing& timing : Move::timingKeys[i])
      {
        const std::string& timingName = timingLabel(i, timing);
        std::print(stream, "    {:<27s} {:14f} [s]\n", timingName, timingMap[i][std::to_underlying(timing)].count());

        // skip subtracting keys "...-Total" for overhead (they are summed qts)
        if (timingName.find("Total") == std::string::npos)
        {
          total -= timingMap[i][std::to_underlying(timing)].count();
        }
      }
      std::print(stream, "    {:<27s} {:14f} [s]\n", "Overhead", total);
    }
  }

  std::print(stream, "\n");
  std::print(stream, "Property sampling:              {:14f} [s]\n", propertySampling.count());
  std::print(stream, "Energy/pressure sampling:       {:14f} [s]\n\n", energyPressureComputation.count());

  std::print(stream, "Production simulation time:     {:14f} [s]\n", totalSimulation.count());
  std::print(stream, "                All summed:     {:14f} [s]\n", total().count());
  std::print(stream, "                  Overhead:     {:14f} [s]\n", totalSimulation.count() - total().count());
  std::print(stream, "\n\n");

  return stream.str();
}

const nlohmann::json MCMoveCpuTime::jsonSystemMCMoveCPUTimeStatistics() const
{
  nlohmann::json status;

  auto writeMove = [&](const Move::Types& moveType)
  {
    const TimingRow& moveTimings = timingMap.at(std::to_underlying(moveType));
    if (moveTimings[std::to_underlying(Move::Timing::Total)] > std::chrono::duration<double>::zero())
    {
      const std::string& moveName = Move::moveNames[std::to_underlying(moveType)];
      double overhead = moveTimings[std::to_underlying(Move::Timing::Total)].count();
      status[moveName]["Total"] = overhead;
      for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(moveType)])
      {
        const std::string& timingName = timingLabel(std::to_underlying(moveType), timing);
        status[moveName][timingName] = moveTimings[std::to_underlying(timing)].count();
        if (timingName.find("Total") == std::string::npos) overhead -= moveTimings[std::to_underlying(timing)].count();
      }
      // (as the moves of the components have it)
      status[moveName]["Overhead"] = overhead;
    }
  };

  for (const Move::Types& moveType : systemMoves)
  {
    writeMove(moveType);
  }
  for (const Move::Types& moveType : crossSystemMoves)
  {
    writeMove(moveType);
  }
  for (const Move::Types& moveType : groupMoves)
  {
    writeMove(moveType);
  }

  status["propertySampling"] = propertySampling.count();
  status["energyPressureSampling"] = energyPressureComputation.count();
  return status;
}

const nlohmann::json MCMoveCpuTime::jsonComponentMCMoveCPUTimeStatistics() const
{
  nlohmann::json status;

  // the moves of a component, as the text report lists them: taken over every move but four, the moves between
  // systems (the Gibbs swaps, whose time is booked on the component too) were written here and again, with other
  // keys, by the system
  for (const Move::Types& moveType : componentMoves)
  {
    const std::size_t i = std::to_underlying(moveType);
    double total = timingMap[i][std::to_underlying(Move::Timing::Total)].count();
    if (total > 0.0)
    {
      status[Move::moveNames[i]]["Total"] = total;
      for (const Move::Timing& timing : Move::timingKeys[i])
      {
        const std::string& timingName = timingLabel(i, timing);
        status[Move::moveNames[i]][timingName] = timingMap[i][std::to_underlying(timing)].count();

        // skip subtracting keys "...-Total" for overhead (they are summed qts)
        if (timingName.find("Total") == std::string::npos)
        {
          total -= timingMap[i][std::to_underlying(timing)].count();
        }
      }
      status[Move::moveNames[i]]["Overhead"] = total;
    }
  }
  return status;
}

const nlohmann::json MCMoveCpuTime::jsonOverallMCMoveCPUTimeStatistics(
    std::chrono::duration<double> totalSimulation) const
{
  nlohmann::json status = jsonComponentMCMoveCPUTimeStatistics();
  status.merge_patch(jsonSystemMCMoveCPUTimeStatistics());

  const Move::Types parallelTempering = Move::Types::ParallelTempering;
  const TimingRow& moveTimings = timingMap.at(std::to_underlying(parallelTempering));
  if (moveTimings[std::to_underlying(Move::Timing::Total)] > std::chrono::duration<double>::zero())
  {
    const std::string& moveName = Move::moveNames[std::to_underlying(parallelTempering)];
    status[moveName]["Total"] = moveTimings[std::to_underlying(Move::Timing::Total)].count();
    for (const Move::Timing& timing : Move::timingKeys[std::to_underlying(parallelTempering)])
    {
      status[moveName][timingLabel(std::to_underlying(parallelTempering), timing)] =
          moveTimings[std::to_underlying(timing)].count();
    }
  }

  status["productionSimulationTime"] = totalSimulation.count();
  status["allSummed"] = total().count();
  status["overhead"] = totalSimulation.count() - total().count();
  return status;
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MCMoveCpuTime& t)
{
  archive << t.versionNumber;

  archive << t.timingMap;

  archive << t.propertySampling;
  archive << t.energyPressureComputation;
  archive << t.pressureFrameworkTime;
  archive << t.pressureIntermolecularTime;
  archive << t.pressureEwaldTime;
  archive << t.pressureTailTime;
  archive << t.pressureRestTime;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MCMoveCpuTime& t)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  t.timingMap = {};
  if (versionNumber == 1)
  {
    // RASPA 3.1.0 predates the fractional moves and the MBX and polarization columns.
    using UpstreamRow = std::array<std::chrono::duration<double>, std::to_underlying(Move::Timing::MBX)>;
    for (auto& row : t.timingMap | std::views::take(Move::countBeforeFractionalReinsertion))
    {
      UpstreamRow times{};
      archive >> times;
      std::ranges::copy(times, row.begin());
    }
  }
  else if (versionNumber == t.versionNumber)
  {
    archive >> t.timingMap;
  }
  else
  {
    throw std::runtime_error(std::format("Unsupported MCMoveCpuTime archive version {}", versionNumber));
  }

  archive >> t.propertySampling;
  archive >> t.energyPressureComputation;
  archive >> t.pressureFrameworkTime;
  archive >> t.pressureIntermolecularTime;
  archive >> t.pressureEwaldTime;
  archive >> t.pressureTailTime;
  archive >> t.pressureRestTime;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("MCMoveCpuTime: Error in binary restart\n"));
  }
#endif

  return archive;
}
