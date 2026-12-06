// Build against the SG writer at 95a92a7d. This reader never advances the Markov chain.
import std;
import archive;
import json;
import monte_carlo;
import system;
import atom;
import atom_dynamics;
import molecule;
import running_energy;
import forcefield;
import vdwparameters;
import mc_moves_move_types;
import mc_moves_statistics;
import mc_moves_cputime;
import mc_moves_probabilities;
import randomnumbers;
import double3;
import double4;
import simd_quatd;

using Json = nlohmann::json;
namespace fs = std::filesystem;

namespace
{
void require(bool valid, std::string_view message)
{
  if (!valid) throw std::runtime_error(std::string(message));
}

// Give the pinned reader an isolated primary file; its .prev recovery must never substitute another generation.
struct Snapshot
{
  fs::path directory;
  explicit Snapshot(const fs::path& source)
  {
    directory = fs::temp_directory_path() / std::format("raspa-sg-v3-{:016x}", std::random_device{}());
    require(fs::create_directory(directory), "could not create a unique checkpoint snapshot directory");
    try { fs::copy_file(source, directory / "primary.bin"); }
    catch (...) { fs::remove(directory); throw; }
  }
  ~Snapshot()
  {
    std::error_code ec;
    fs::remove(directory / "primary.bin", ec);
    fs::remove(directory, ec);
  }
};

template<class T>
std::string capsule(const T& value)
{
  std::ostringstream bytes(std::ios::out | std::ios::binary);
  std::ofstream stream;
  stream.std::ios::rdbuf(bytes.rdbuf());
  Archive<std::ofstream> ar(stream);
  ar << value;
  require(stream.good(), "failed to write typed archive capsule");
  constexpr char digits[] = "0123456789abcdef";
  std::string result;
  for (unsigned char ch : bytes.view())
  {
    result.push_back(digits[ch >> 4]);
    result.push_back(digits[ch & 15]);
  }
  return result;
}

#define MEMBER(owner, member) {#member, (owner).member}
#define SECONDS(owner, member) {#member, (owner).member.count()}

template<class T>
Json optional(const std::optional<T>& x) { return x ? Json(*x) : Json(nullptr); }

Json energy(const RunningEnergy& e)
{
  return Json{MEMBER(e, frameworkMoleculeVDW), MEMBER(e, tail), MEMBER(e, mbxEnergy),
              {"potentialEnergy", e.potentialEnergy()}};
}

Json probabilities(const MCMoveProbabilities& p)
{
  Json out = Json::object();
  require(p.probabilities.size() == Move::moveNames.size(), "unknown move probability table shape");
  for (std::size_t i = 0; i < p.probabilities.size(); ++i)
  {
    if (p.probabilities[i] == 0.0) continue;
    const auto move = static_cast<Move::Types>(i);
    require(move == Move::Types::Translation || move == Move::Types::Rotation ||
            move == Move::Types::ReinsertionCBMC || move == Move::Types::SwapCBMC,
            "this SG exchange supports translation, rotation, reinsertion CBMC and swap CBMC only");
    out[Move::moveNames[i]] = p.probabilities[i];
  }
  return out;
}

template<class T>
Json stats(const T& v)
{
  return Json{MEMBER(v, counts), MEMBER(v, constructed), MEMBER(v, accepted), MEMBER(v, allCounts),
              MEMBER(v, totalCounts), MEMBER(v, totalConstructed), MEMBER(v, totalAccepted),
              MEMBER(v, maxChange), MEMBER(v, targetAcceptance), MEMBER(v, lowerLimit),
              MEMBER(v, upperLimit), MEMBER(v, optimize)};
}

Json moveStats(const MCMoveStatistics& v)
{
  Json out = Json::object();
  for (std::size_t i = 0; i < v.stats.size(); ++i)
  {
    const auto m = static_cast<Move::Types>(i);
    const bool active = m == Move::Types::Translation || m == Move::Types::Rotation ||
                        m == Move::Types::ReinsertionCBMC || m == Move::Types::SwapCBMC;
    const Json values = std::visit([](const auto& x) { return stats(x); }, v.stats[i]);
    if (active) out[Move::moveNames[i]] = values;
    else require(values == std::visit([](const auto& x) { return stats(x); }, MCMoveStatistics{}.stats[i]),
                 "archived statistics for a move outside the ordinary SG move set");
  }
  return out;
}

Json moveTime(const MCMoveCpuTime& t)
{
  Json rows = Json::object();
  for (std::size_t i = 0; i < t.timingMap.size(); ++i)
    for (std::size_t j = 0; j < t.timingMap[i].size(); ++j)
      if (t.timingMap[i][j].count() != 0.0) rows[Move::moveNames[i]][Move::timingNames[j]] = t.timingMap[i][j].count();
  return Json{{"moves", rows}, SECONDS(t, propertySampling), SECONDS(t, energyPressureComputation),
              SECONDS(t, pressureFrameworkTime), SECONDS(t, pressureIntermolecularTime),
              SECONDS(t, pressureEwaldTime), SECONDS(t, pressureTailTime), SECONDS(t, pressureRestTime)};
}

Json forceField(const ForceField& f)
{
  Json rows = Json::array(), atoms = Json::array();
  for (const auto& a : f.pseudoAtoms)
    atoms.push_back(Json{MEMBER(a, name), MEMBER(a, framework), MEMBER(a, mass), MEMBER(a, charge),
                         MEMBER(a, polarizability), MEMBER(a, atomicNumber), MEMBER(a, oxidationState)});
  for (const auto& pair : f.data)
  {
    rows.push_back(Json{{"type", VDWParameters::nameOfType(pair.type)}, {"parameters", {pair.parameters.x, pair.parameters.y,
                        pair.parameters.z, pair.parameters.w}},
                        {"parameters2", {pair.parameters2.x, pair.parameters2.y, pair.parameters2.z, pair.parameters2.w}}, MEMBER(pair, shift), MEMBER(pair, tailCorrectionEnergy),
                        MEMBER(pair, tailCorrectionPressure)});
  }
  return Json{{"pseudoAtoms", atoms}, {"pairs", rows}, MEMBER(f, shiftPotentials), MEMBER(f, tailCorrections),
              MEMBER(f, cutOffFrameworkVDW), MEMBER(f, cutOffMoleculeVDW), MEMBER(f, cutOffCoulomb),
              MEMBER(f, useDualCutOff), MEMBER(f, dualCutOff), MEMBER(f, useCharge), MEMBER(f, omitEwaldFourier),
              MEMBER(f, EwaldPrecision), MEMBER(f, EwaldAlpha), {"chargeMethod", std::to_underlying(f.chargeMethod)},
              {"numberOfWaveVectors", {f.numberOfWaveVectors.x, f.numberOfWaveVectors.y, f.numberOfWaveVectors.z}},
              MEMBER(f, numberOfTrialDirections), MEMBER(f, numberOfFirstBeadPositions), MEMBER(f, omitInterInteractions),
              MEMBER(f, energyOverlapCriteria), MEMBER(f, minimumRosenbluthFactor)};
}

Json exchange(MonteCarlo& mc)
{
  require(mc.simulationStage == MonteCarlo::SimulationStage::Equilibration && mc.systems.size() == 1,
          "SG v3 exchange requires one equilibration system; production accumulators are unsupported");
  require(!mc.mbxBlockClock.candidate && !mc.mbxBlockClock.attempted && !mc.mbxBlockClock.length &&
          !mc.mbxBlockClock.completed, "SG v3 exchange cannot migrate a started production block");
  System& s = mc.systems.front();
  require(s.useMBX && s.framework && s.framework->rigid && !s.framework->mixed && s.components.size() == 1,
          "SG v3 exchange requires one fixed framework and one MBX component");
  auto& c = s.components.front();
  require(c.rigid && c.atoms.size() == 3 && c.name == "co2" && !c.hasFractionalMolecule,
          "SG v3 exchange requires integer rigid co2");
  require(!s.hasExternalField && !s.thermostat && !s.thermobarostat &&
          !s.propertyVolumeEvolution && !s.propertyConservedEnergyEvolution &&
          !s.propertyElasticConstantsFluctuation && !s.propertyConventionalRadialDistributionFunction &&
          !s.propertyRadialDistributionFunction && !s.propertyDensityGrid && !s.averageEnergyHistogram &&
          !s.averageNumberOfMoleculesHistogram && !s.propertyMoleculeProperties && !s.propertyMSD &&
          !s.propertyVACF && !s.writeLammpsData && !s.samplePDBMovie,
          "unsupported active field, ensemble or property history in SG v3 checkpoint");
  const auto n = s.numberOfIntegerMoleculesPerComponent.at(0);
  require(s.numberOfMoleculesPerComponent.at(0) == n && s.moleculeData.size() == n &&
          s.spanOfMoleculeAtoms().size() == 3 * n, "unsupported fractional or non-CO2 molecule layout");
  Json body = Json::array(), guest = Json::array(), host = Json::array(), molecules = Json::array();
  for (const Atom& a : c.atoms) body.push_back(a);
  for (const Atom& a : s.spanOfMoleculeAtoms())
  {
    require(!a.isFractional && a.groupId == 0 && a.scalingVDW == 1 && a.scalingCoulomb == 1,
            "fractional guest site in SG v3 checkpoint");
    guest.push_back(a);
  }
  for (const Atom& a : s.spanOfFrameworkAtoms()) host.push_back(a);
  Json dynamics = Json::array();
  for (const auto& a : s.spanOfMoleculeDynamics()) dynamics.push_back(Json{MEMBER(a, velocity), MEMBER(a, gradient)});
  for (const auto& a : s.spanOfFrameworkDynamics())
    require(a.velocity == double3{} && a.gradient == double3{}, "mobile framework dynamics in rigid SG exchange");
  for (const Molecule& m : s.moleculeData)
  {
    Json item(m);
    item["invMass"] = m.invMass;
    molecules.push_back(item);
  }
  Json cbmc = Json::array();
  for (const auto& v : c.cbmc_moves_statistics)
    cbmc.push_back(Json{{"bondLengthChange", stats(v.bondLengthChange)}, {"bendAngleChange", stats(v.bendAngleChange)},
                        {"conePositionChange", stats(v.conePositionChange)}, {"ringDisplacementChange", stats(v.ringDisplacementChange)},
                        {"ringRotationChange", stats(v.ringRotationChange)}, {"ringCrankshaftMove", stats(v.ringCrankshaftMove)}});
  const auto& cell = s.simulationBox.cell;
  Json system{{"frameworkName", s.framework->name}, {"componentName", c.name}, MEMBER(s, temperature),
              {"inputPressure", s.input_pressure}, MEMBER(s, pressure), MEMBER(s, beta), MEMBER(s, heliumVoidFraction),
              {"cell", {cell.v[0], cell.v[1], cell.v[2]}}, {"componentAtoms", body}, {"guestAtoms", guest},
              {"frameworkAtoms", host}, {"guestDynamics", dynamics}, {"molecules", molecules}, {"componentCBMCStatistics", cbmc},
              {"runningEnergies", energy(s.runningEnergies)}, {"moveStatistics", moveStats(s.mc_moves_statistics)},
              {"componentMoveStatistics", moveStats(c.mc_moves_statistics)}, {"moveCpuTime", moveTime(s.mc_moves_cputime)},
              {"componentMoveCpuTime", moveTime(c.mc_moves_cputime)}, {"moveProbabilities", probabilities(s.mc_moves_probabilities)},
              {"componentMoveProbabilities", probabilities(c.mc_moves_probabilities)}, {"forceField", forceField(s.forceField)},
              MEMBER(s, mbxSettingsFilePath), {"mbxCacheFrameworkField", optional(s.mbxCacheFrameworkField)},
              {"mbxReuseStateEnergy", optional(s.mbxReuseStateEnergy)}, {"mbxCBMCBlockLength", optional(s.mbxCBMCBlockLength)},
              MEMBER(s, writeEnergyLog), MEMBER(s, computeZeroLoadingHeatOfAdsorption),
              MEMBER(s, elecPermFrameworkMBX), MEMBER(c, startingBead), MEMBER(c, molFraction),
              {"fugacityCoefficient", optional(c.fugacityCoefficient)}, {"idealGasRosenbluthWeight", optional(c.idealGasRosenbluthWeight)}};
  std::ifstream mbxFile(s.mbxSettingsFilePath);
  require(mbxFile.good(), "cannot read the original MBX settings file");
  system["mbxSettingsJson"] = Json::parse(mbxFile);
  std::array<double, 7> exactTerms{};
  const auto exact = s.computeTotalEnergies(exactTerms);
  system["exactEnergies"] = energy(exact);
  system["exactMBXTerms"] = exactTerms;
  Json driver{MEMBER(mc, outputToFiles), MEMBER(mc, currentCycle), MEMBER(mc, absoluteCurrentCycle),
              MEMBER(mc, numberOfProductionCycles), MEMBER(mc, numberOfPreInitializationCycles),
              MEMBER(mc, numberOfInitializationCycles), MEMBER(mc, numberOfEquilibrationCycles), MEMBER(mc, numberOfSteps),
              MEMBER(mc, printEvery), MEMBER(mc, writeRestartEvery), MEMBER(mc, writeBinaryRestartEvery),
              MEMBER(mc, rescaleWangLandauEvery), MEMBER(mc, optimizeMCMovesEvery), MEMBER(mc, fractionalMoleculeSystem),
              {"simulationStage", std::to_underlying(mc.simulationStage)}, SECONDS(mc, totalPreInitializationSimulationTime),
              SECONDS(mc, totalInitializationSimulationTime), SECONDS(mc, totalEquilibrationSimulationTime),
              SECONDS(mc, totalProductionSimulationTime), SECONDS(mc, totalSimulationTime)};
  std::ostringstream state;
  state << mc.random.mt;
  Json rng{MEMBER(mc.random, seed), MEMBER(mc.random, count), {"engine", state.str()}};
  Json capsules{{"estimation", capsule(mc.estimation)}, {"lambdaGC", capsule(c.lambdaGC)},
                {"lambdaGibbs", capsule(c.lambdaGibbs)}};
  if (s.propertyNumberOfMoleculesEvolution)
    capsules["propertyNumberOfMoleculesEvolution"] = capsule(s.propertyNumberOfMoleculesEvolution);
  return Json{{"schema", "raspa3-sg-v3-equilibration/1"}, {"driver", driver},
              {"rng", rng}, {"system", system}, {"capsules", capsules}};
}
}

int main(int argc, char** argv)
{
  try
  {
    require(argc == 3, "usage: raspa3-legacy-export OLD_CHECKPOINT EXCHANGE.json");
    Snapshot file(argv[1]);
    const auto checkpoint = file.directory / "primary.bin";
    std::ifstream header(checkpoint, std::ios::binary);
    header.seekg(20);
    std::uint64_t version{};
    header.read(reinterpret_cast<char*>(&version), sizeof(version));
    require(header && version == 3, "expected SG Monte Carlo v3 checkpoint");
    MonteCarlo mc;
    readBinaryRestartFile(mc, checkpoint.string());
    const auto result = exchange(mc).dump();
    std::ofstream output(argv[2], std::ios::out | std::ios::noreplace);
    require(output.is_open(), "could not create a new exchange JSON at the requested path");
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output << result << '\n';
    output.close();
    return 0;
  }
  catch (const std::exception& e)
  {
    std::cerr << "SG v3 export failed: " << e.what() << '\n';
    return 1;
  }
}
