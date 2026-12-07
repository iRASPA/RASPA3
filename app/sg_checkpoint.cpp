#include "sg_checkpoint.hpp"

import std;
import archive;
import atom;
import atom_dynamics;
import averages;
import component;
import double3;
import forcefield;
import framework;
import input_reader;
import json;
import mc_moves_cputime;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import molecule;
import monte_carlo;
import randomnumbers;
import running_energy;
import simulationbox;
import system;
import units;
import vdwparameters;

namespace
{
using Json = nlohmann::json;

void require(bool condition, std::string_view message)
{
  if (!condition) throw std::runtime_error(std::format("SG checkpoint import: {}", message));
}

void match(double actual, double expected, std::string_view name, double absTolerance = 1e-10, double relTolerance = 1e-11)
{
  // An ordered <= comparison rejects invalid numbers as well as disagreements.
  require(std::abs(actual - expected) <= absTolerance + relTolerance * std::max(std::abs(actual), std::abs(expected)),
          std::format("{} differs (native {}, archived {})", name, actual, expected));
}

std::size_t namedIndex(const auto& names, const std::string& name)
{
  auto entry = std::ranges::find(names, name);
  require(entry != names.end(), std::format("unknown legacy counter '{}'", name));
  return static_cast<std::size_t>(entry - names.begin());
}

void restoreOneStat(auto& stats, const Json& data)
{
  data.at("counts").get_to(stats.counts);
  data.at("constructed").get_to(stats.constructed);
  data.at("accepted").get_to(stats.accepted);
  data.at("allCounts").get_to(stats.allCounts);
  data.at("totalCounts").get_to(stats.totalCounts);
  data.at("totalConstructed").get_to(stats.totalConstructed);
  data.at("totalAccepted").get_to(stats.totalAccepted);
  data.at("maxChange").get_to(stats.maxChange);
  data.at("targetAcceptance").get_to(stats.targetAcceptance);
  data.at("lowerLimit").get_to(stats.lowerLimit);
  data.at("upperLimit").get_to(stats.upperLimit);
  data.at("optimize").get_to(stats.optimize);
  stats.markReported();
}

void restoreStats(MCMoveStatistics& target, const Json& archived)
{
  for (const auto& [name, data] : archived.items())
  {
    std::visit([&](auto& stats) {
      restoreOneStat(stats, data);
    }, target.stats[namedIndex(Move::moveNames, name)]);
  }
}

void checkProbabilities(const MCMoveProbabilities& target, const Json& archived)
{
  for (std::size_t i = 0; i < Move::moveNames.size(); ++i)
    match(target.probabilities[i], archived.value(Move::moveNames[i], 0.0), Move::moveNames[i]);
}

void restoreTiming(MCMoveCpuTime& target, const Json& data)
{
  for (const auto& [move, timings] : data.at("moves").items())
    for (const auto& [category, value] : timings.items())
      target.timingMap[namedIndex(Move::moveNames, move)][namedIndex(Move::timingNames, category)] =
          std::chrono::duration<double>(value.get<double>());
  auto seconds = [&](const char* key) { return std::chrono::duration<double>(data.at(key).get<double>()); };
  target.propertySampling = seconds("propertySampling");
  target.energyPressureComputation = seconds("energyPressureComputation");
  target.pressureFrameworkTime = seconds("pressureFrameworkTime");
  target.pressureIntermolecularTime = seconds("pressureIntermolecularTime");
  target.pressureEwaldTime = seconds("pressureEwaldTime");
  target.pressureTailTime = seconds("pressureTailTime");
  target.pressureRestTime = seconds("pressureRestTime");
}

void matchSite(const Atom& a, const Json& record, bool checkPosition)
{
  require(a.type == record.at("type").get<unsigned int>(), "pseudo-atom type differs");
  match(a.charge, record.at("charge"), "site charge");
  if (checkPosition)
    for (std::size_t k = 0; k < 3; ++k) match(a.position[k], record.at("position").at(k), "site position", 1e-8);
}

void restoreCoordinates(System& s, const Json& old)
{
  auto& component = s.components.at(0);
  const auto framework = s.spanOfFrameworkAtoms();
  const auto& savedFramework = old.at("frameworkAtoms");
  require(framework.size() == savedFramework.size(), "framework site count differs");
  for (std::size_t i = 0; i < framework.size(); ++i) matchSite(framework[i], savedFramework.at(i), true);
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      match(s.simulationBox.cell[i][j], old.at("cell").at(i).at(j), "periodic cell");
  const auto& templateAtoms = old.at("componentAtoms");
  require(templateAtoms.size() == component.atoms.size() && templateAtoms.size() == 3, "CO2 template differs");
  for (std::size_t i = 0; i < templateAtoms.size(); ++i) matchSite(component.atoms[i], templateAtoms.at(i), true);

  const auto& atoms = old.at("guestAtoms");
  const auto molecules = old.at("molecules").get<std::vector<Molecule>>();
  require(atoms.size() == 3 * molecules.size(), "invalid rigid CO2 atom count");
  while (s.numberOfMoleculesPerComponent.at(0))
  {
    const auto last = s.numberOfMoleculesPerComponent.at(0) - 1;
    s.deleteMolecule(0, last, s.spanOfMolecule(0, last));
  }
  for (std::size_t i = 0; i < molecules.size(); ++i)
  {
    const auto& molecule = molecules[i];
    require(molecule.componentId == 0 && molecule.numberOfAtoms == 3, "invalid molecule record");
    std::vector<Atom> sites;
    for (std::size_t j = 0; j < 3; ++j)
    {
      const auto& record = atoms.at(3*i + j);
      auto a = record.get<Atom>();
      matchSite(component.atoms[j], record, false);
      require(a.moleculeId == i && a.componentId == 0 && !a.isFractional && a.scalingCoulomb == 1.0 &&
              a.scalingVDW == 1.0, "invalid integer-molecule assignment or scaling");
      sites.push_back(a);
    }
    s.insertMolecule(0, molecule, std::move(sites));
  }
  s.resetAtomTags();
  s.invalidateCellList();
  s.rebuildConfigurationDerivedState();
}

// A common-type capsule is written with the old serializer and read with its matching new serializer.
void readCapsule(const Json& record, const std::filesystem::path& temporary, auto& value)
{
  const auto encoded = record.get<std::string>();
  require(encoded.size() % 2 == 0, "odd capsule length");
  std::ofstream bytes(temporary, std::ios::binary | std::ios::trunc);
  for (std::size_t i = 0; i < encoded.size(); i += 2)
  {
    unsigned int byte{};
    const auto [end, ec] = std::from_chars(encoded.data()+i, encoded.data()+i+2, byte, 16);
    require(ec == std::errc{} && end == encoded.data()+i+2, "invalid capsule encoding");
    bytes.put(static_cast<char>(byte));
  }
  bytes.close();
  require(static_cast<bool>(bytes), "failed to store capsule");
  std::ifstream file(temporary, std::ios::binary);
  Archive<std::ifstream> archive(file);
  archive.preOfficialMerge = true;
  archive >> value;
  require(file.good() && file.peek() == std::char_traits<char>::eof(), "incompatible capsule layout");
  file.close();
  std::filesystem::remove(temporary);
}

}  // namespace

namespace
{
void checkForceField(const ForceField& f, const Json& old, const System& system)
{
  require(old.at("pseudoAtoms").size() == f.pseudoAtoms.size() && old.at("pairs").size() == f.data.size(),
          "force field pair table shape differs");
  const auto nTypes = f.pseudoAtoms.size();
  require(f.data.size() == nTypes*nTypes, "force field pair table is not square");
  std::vector<bool> present(nTypes), guest(nTypes);
  for (const auto& a : system.spanOfFrameworkAtoms()) present.at(a.type) = true;
  for (const auto& a : system.components.front().atoms) { guest.at(a.type) = true; present.at(a.type) = true; }
  for (std::size_t i = 0; i < f.pseudoAtoms.size(); ++i)
  {
    const auto& a = f.pseudoAtoms[i];
    const auto& entry = old.at("pseudoAtoms").at(i);
    require(a.name == entry.at("name") && a.atomicNumber == entry.at("atomicNumber") &&
            a.oxidationState == entry.at("oxidationState"), std::format("force-field atom {} differs", i));
    // The new system assigns the framework flag from the actual CIF. An unused library type can
    // be declared as a framework type in the SG file without appearing in this framework or guest.
    if (present[i]) require(a.framework == entry.at("framework"), std::format("framework flag differs for {}", a.name));
    match(a.mass, entry.at("mass"), "atomic mass");
    match(a.charge, entry.at("charge"), "atom charge");
    match(a.polarizability, entry.at("polarizability"), "polarizability");
  }
  const auto oldShift = old.at("shiftPotentials").get<std::vector<bool>>();
  const auto oldTail = old.at("tailCorrections").get<std::vector<bool>>();
  auto four = [](const auto& v) { return std::array<double,4>{v.x, v.y, v.z, v.w}; };
  for (std::size_t i = 0; i < f.data.size(); ++i)
  {
    // Fixed-host MBX evaluates classical pairs only for host/guest and guest/guest species.
    const auto a = i / nTypes, b = i % nTypes;
    if (!present[a] || !present[b] || (!guest[a] && !guest[b])) continue;
    const auto names = std::format("{} / {}", f.pseudoAtoms[a].name, f.pseudoAtoms[b].name);
    const auto& pair = f.data[i];
    const auto& entry = old.at("pairs").at(i);
    const auto nativeType = VDWParameters::nameOfType(pair.type);
    const auto oldType = entry.at("type").get<std::string>();
    require(nativeType == oldType, std::format("pair {} (index {}): native {}, archived {}", names, i, nativeType, oldType));
    require(f.shiftPotentials.at(i) == oldShift.at(i) && f.tailCorrections.at(i) == oldTail.at(i),
            std::format("shift or tail-correction flag differs for pair {}", names));
    // The None potential is identically zero; old and new mixing rules leave different unused placeholders.
    const auto p = four(pair.parameters), q = four(pair.parameters2);
    for (std::size_t j = 0; pair.type != VDWParameters::Type::None && j < 4; ++j)
    {
      match(p[j], entry.at("parameters").at(j), "pair parameter");
      match(q[j], entry.at("parameters2").at(j), "derived pair parameter");
    }
    match(pair.shift, entry.at("shift"), "pair energy shift");
    match(pair.tailCorrectionEnergy, entry.at("tailCorrectionEnergy"), "pair tail energy");
    match(pair.tailCorrectionPressure, entry.at("tailCorrectionPressure"), "pair tail pressure");
  }
  require(f.useCharge == old.at("useCharge") && f.omitInterInteractions == old.at("omitInterInteractions") &&
          f.omitEwaldFourier == old.at("omitEwaldFourier") &&
          std::to_underlying(f.chargeMethod) == old.at("chargeMethod"), "electrostatics/VDW settings differ");
  match(f.cutOffFrameworkVDW, old.at("cutOffFrameworkVDW"), "framework VDW cutoff");
  match(f.cutOffMoleculeVDW, old.at("cutOffMoleculeVDW"), "molecule VDW cutoff");
  match(f.cutOffCoulomb, old.at("cutOffCoulomb"), "Coulomb cutoff");
  match(f.EwaldAlpha, old.at("EwaldAlpha"), "Ewald alpha");
  match(f.EwaldPrecision, old.at("EwaldPrecision"), "Ewald precision");
  const Json waves{f.numberOfWaveVectors.x, f.numberOfWaveVectors.y, f.numberOfWaveVectors.z};
  // The MBX target uses its own PME settings. The ordinary automatic RASPA grid serves the
  // classical diagnostic; its truncation changed upstream. Preserve explicitly selected grids.
  if (!f.automaticEwald)
    require(waves == old.at("numberOfWaveVectors"), "explicit classical Ewald wave vectors differ");
  else if (waves != old.at("numberOfWaveVectors"))
    std::println("Automatic classical Ewald grid: archived {}, native {}. MBX PME settings match.",
                 old.at("numberOfWaveVectors").dump(), waves.dump());
  require(f.settings.numberOfTrialDirections == old.at("numberOfTrialDirections") &&
          f.settings.numberOfFirstBeadPositions == old.at("numberOfFirstBeadPositions"), "CBMC trial counts differ");
  match(f.energyOverlapCriteria, old.at("energyOverlapCriteria"), "overlap criterion");
}

template<class T>
void matchOptional(const std::optional<T>& v, const Json& old, std::string_view key)
{
  require(v.has_value() == !old.is_null(), std::format("{} presence differs", key));
  if (v) require(*v == old.get<T>(), std::format("{} differs", key));
}

void checkModel(System& s, const Json& old)
{
  require(s.framework && s.usesMBX() && s.components.size() == 1 && s.components.front().rigid &&
          !s.framework->hasMobileAtoms() && !s.hasExternalField, "expected one fixed host and one rigid MBX guest");
  const auto& c = s.components.front();
  require(c.name == old.at("componentName") && s.framework->name == old.at("frameworkName"), "component name differs");
  match(s.temperature, old.at("temperature"), "temperature");
  match(s.input_pressure, old.at("inputPressure"), "input pressure");
  match(s.pressure, old.at("pressure"), "pressure");
  // The pinned SG writer used an independent SI kB literal. The official engine now uses R/NA.
  // Both use identical internal energy units; compare beta*kB in inverse kelvin at the original precision.
  constexpr double sgBoltzmannConstant = 1.380650324e-23;  // J/K at 95a92a7d
  const double archivedBeta = old.at("beta").get<double>();
  match(s.beta * Units::KB, archivedBeta * sgBoltzmannConstant / Units::EnergyConversionFactor,
        "inverse temperature in 1/K");
  std::println("Beta at {} K (inverse RASPA energy): SG {:.16g}, native {:.16g}.", s.temperature, archivedBeta, s.beta);
  match(s.heliumVoidFraction, old.at("heliumVoidFraction"), "helium void fraction");
  match(s.mbxFrameworkPermanentEnergy, old.at("elecPermFrameworkMBX"), "bare framework electrostatic energy", 1e-6);
  require(Json::parse(s.mbxSettings) == old.at("mbxSettingsJson"), "MBX settings JSON differs");
  require(c.startingBead == old.at("startingBead"), "CBMC starting bead differs");
  match(c.molFraction, old.at("molFraction"), "composition");
  matchOptional(c.fugacityCoefficient, old.at("fugacityCoefficient"), "fugacity coefficient");
  matchOptional(c.idealGasRosenbluthWeight, old.at("idealGasRosenbluthWeight"), "ideal-gas Rosenbluth weight");
  checkProbabilities(s.mc_moves_probabilities, old.at("moveProbabilities"));
  checkProbabilities(c.mc_moves_probabilities, old.at("componentMoveProbabilities"));
  checkForceField(s.forceField, old.at("forceField"), s);
  matchOptional(s.mbxCBMCBlockLength, old.at("mbxCBMCBlockLength"), "block length");
  require(s.writeEnergyLog == old.at("writeEnergyLog") &&
          s.computeZeroLoadingHeatOfAdsorption == old.at("computeZeroLoadingHeatOfAdsorption"),
          "energy output option differs");
}

void restoreCBMC(Component& component, const Json& saved)
{
  require(component.cbmcMoveStatistics.size() == saved.size(), "internal CBMC table shape differs");
  for (std::size_t i = 0; i < saved.size(); ++i)
  {
    auto& target = component.cbmcMoveStatistics[i];
    const auto& entry = saved.at(i);
    // These flexible-bead proposals were removed upstream and cannot run for ordinary rigid CO2.
    for (const char* key : {"bondLengthChange", "bendAngleChange", "conePositionChange"})
      for (const char* member : {"counts", "constructed", "accepted", "allCounts", "totalCounts",
                                 "totalConstructed", "totalAccepted"})
        require(entry.at(key).at(member) == 0, "archived internal flexible-bead statistics");
    restoreOneStat(target.ringDisplacementChange, entry.at("ringDisplacementChange"));
    restoreOneStat(target.ringRotationChange, entry.at("ringRotationChange"));
    restoreOneStat(target.ringCrankshaftMove, entry.at("ringCrankshaftMove"));
  }
}

void restoreDriver(MonteCarlo& mc, const Json& old)
{
  require(old.at("simulationStage") == 3 && mc.numberOfEquilibrationCycles == old.at("numberOfEquilibrationCycles") &&
          mc.numberOfProductionCycles == old.at("numberOfProductionCycles") &&
          mc.numberOfInitializationCycles == old.at("numberOfInitializationCycles") &&
          mc.numberOfPreInitializationCycles == old.at("numberOfPreInitializationCycles"), "schedule or phase differs");
  mc.simulationStage = MonteCarlo::SimulationStage::Equilibration;
  old.at("outputToFiles").get_to(mc.outputToFiles);
  old.at("currentCycle").get_to(mc.currentCycle);
  old.at("absoluteCurrentCycle").get_to(mc.absoluteCurrentCycle);
  old.at("numberOfSteps").get_to(mc.numberOfSteps);
  old.at("fractionalMoleculeSystem").get_to(mc.fractionalMoleculeSystem);
  old.at("printEvery").get_to(mc.printEvery);
  old.at("writeRestartEvery").get_to(mc.writeRestartEvery);
  old.at("writeBinaryRestartEvery").get_to(mc.writeBinaryRestartEvery);
  old.at("rescaleWangLandauEvery").get_to(mc.rescaleWangLandauEvery);
  old.at("optimizeMCMovesEvery").get_to(mc.optimizeMCMovesEvery);
  require(mc.currentCycle < mc.numberOfEquilibrationCycles && mc.absoluteCurrentCycle ==
          mc.numberOfInitializationCycles + mc.numberOfPreInitializationCycles + mc.currentCycle,
          "chronological cycle position is inconsistent");
  auto time = [&](const char* name){ return std::chrono::duration<double>(old.at(name).get<double>()); };
  mc.totalPreInitializationSimulationTime = time("totalPreInitializationSimulationTime");
  mc.totalInitializationSimulationTime = time("totalInitializationSimulationTime");
  mc.totalEquilibrationSimulationTime = time("totalEquilibrationSimulationTime");
  mc.totalProductionSimulationTime = time("totalProductionSimulationTime");
  mc.totalSimulationTime = time("totalSimulationTime");
}

void restoreCycleLength(MonteCarlo& mc)
{
  const auto start = mc.numberOfEquilibrationCycles / 2;
  if (mc.currentCycle < start) return;
  const auto& history = mc.systems[0].propertyNumberOfMoleculesEvolution;
  const auto offset = mc.absoluteCurrentCycle - mc.currentCycle;
  require(history && history->sampleEvery == 1 && history->result.size() == 1 &&
          history->result[0].size() > mc.absoluteCurrentCycle, "complete second-half equilibration occupations required");
  for (std::size_t i = start; i <= mc.currentCycle; ++i)
    mc.productionCycleLength.sample(history->result[0][offset+i]);
}

void checkEndpoint(System& s, const Json& record)
{
  std::array<double,7> terms{};
  const auto energies = s.computeTotalEnergies(terms);
  const auto& old = record.at("exactEnergies");
  match(energies.mbxEnergy, old.at("mbxEnergy"), "MBX energy", 1e-6);
  match(energies.frameworkMoleculeVDW, old.at("frameworkMoleculeVDW"), "framework/CO2 pair energy", 1e-6);
  match(energies.tail, old.at("tail"), "tail energy", 1e-6);
  match(energies.potentialEnergy(), old.at("potentialEnergy"), "retained potential energy", 1e-6);
  for (std::size_t i=0; i<terms.size(); ++i)
    match(terms[i], record.at("exactMBXTerms").at(i), "MBX energy term (kcal/mol)", 1e-7);
  s.runningEnergies = energies;
}
}

void importSGCheckpoint(const char* exchangeFile, const char* directory)
{
  namespace fs = std::filesystem;
  std::ifstream file(exchangeFile);
  require(file.good(), "cannot open exchange file");
  auto doc = Json::parse(file);
  require(doc.at("schema") == "raspa3-sg-v3-equilibration/1", "unsupported exchange version or phase");
  const auto& old = doc.at("system");
  InputReader reader("simulation.json");
  require(reader.simulationType == InputReader::SimulationType::MonteCarlo && reader.systems.size() == 1,
          "requires matching ordinary Monte Carlo simulation input");
  MonteCarlo mc(reader);
  auto& s = mc.systems.front();
  restoreDriver(mc, doc.at("driver"));
  checkModel(s, old);
  auto& component = s.components.front();
  restoreCoordinates(s, old);
  auto dynamics = s.spanOfMoleculeDynamics();
  require(dynamics.size() == old.at("guestDynamics").size(), "guest dynamics length differs");
  for (std::size_t i = 0; i < dynamics.size(); ++i)
  {
    old.at("guestDynamics").at(i).at("velocity").get_to(dynamics[i].velocity);
    old.at("guestDynamics").at(i).at("gradient").get_to(dynamics[i].gradient);
  }
  checkEndpoint(s, old);
  restoreStats(s.mc_moves_statistics, old.at("moveStatistics"));
  restoreStats(component.mc_moves_statistics, old.at("componentMoveStatistics"));
  restoreTiming(s.mc_moves_cputime, old.at("moveCpuTime"));
  restoreTiming(component.mc_moves_cputime, old.at("componentMoveCpuTime"));
  restoreCBMC(component, old.at("componentCBMCStatistics"));
  const auto& rng = doc.at("rng");
  rng.at("seed").get_to(mc.random.seed);
  rng.at("count").get_to(mc.random.count);
  mc.random.setEngineState(rng.at("engine").get<std::string>());
  const fs::path dest(directory);
  require(fs::create_directory(dest), "output directory must be new");
  const fs::path scratch = dest / "import-capsule.tmp", pending = dest / "import-pending.bin";
  try
  {
    const auto& capsules = doc.at("capsules");
    require(capsules.size() == 3uz + capsules.contains("propertyNumberOfMoleculesEvolution") &&
            s.propertyNumberOfMoleculesEvolution.has_value() == capsules.contains("propertyNumberOfMoleculesEvolution"),
            "property history configuration differs");
    readCapsule(capsules.at("estimation"), scratch, mc.estimation);
    readCapsule(capsules.at("lambdaGC"), scratch, component.lambdaGC);
    readCapsule(capsules.at("lambdaGibbs"), scratch, component.lambdaGibbs);
    if (s.propertyNumberOfMoleculesEvolution)
      readCapsule(capsules.at("propertyNumberOfMoleculesEvolution"), scratch, s.propertyNumberOfMoleculesEvolution);
    restoreCycleLength(mc);
    writeBinaryRestartFile(mc, pending.string());
    MonteCarlo verified;
    readBinaryRestartFile(verified, pending.string());
    require(mc.currentCycle == verified.currentCycle && mc.absoluteCurrentCycle == verified.absoluteCurrentCycle &&
            mc.random.engineState() == verified.random.engineState() && mc.random.count == verified.random.count &&
            mc.simulationStage == verified.simulationStage, "native checkpoint failed RNG or chronology readback");
    auto& copy = verified.systems.at(0);
    require(copy.spanOfMoleculeAtoms().size() == s.spanOfMoleculeAtoms().size() &&
            copy.mc_moves_statistics == s.mc_moves_statistics && copy.components[0].mc_moves_statistics == component.mc_moves_statistics,
            "native checkpoint failed molecule-count or move-statistics readback");
    for (std::size_t i=0; i<s.spanOfMoleculeAtoms().size(); ++i)
      require(copy.spanOfMoleculeAtoms()[i].position == s.spanOfMoleculeAtoms()[i].position, "native atom position changed");
    require(verified.estimation == mc.estimation && copy.components[0].lambdaGC == component.lambdaGC &&
            copy.components[0].lambdaGibbs == component.lambdaGibbs, "native estimator or occupancy readback failed");
    if (s.propertyNumberOfMoleculesEvolution)
    {
      const auto& a = *s.propertyNumberOfMoleculesEvolution;
      const auto& b = copy.propertyNumberOfMoleculesEvolution.value();
      require(a.numberOfComponents == b.numberOfComponents && a.sampleEvery == b.sampleEvery &&
              a.totalSamples == b.totalSamples && a.writeEvery == b.writeEvery && a.result == b.result,
              "native molecule-count history readback failed");
    }
    checkEndpoint(copy, old);
    fs::rename(pending, dest / "restart_data.bin");
  }
  catch (...)
  {
    std::error_code ec;
    fs::remove(scratch, ec);
    fs::remove(pending, ec);
    fs::remove(dest, ec);
    throw;
  }
  std::println("Imported SG equilibration cycle {} (absolute {}), {} CO2, RNG count {}. Next equilibration cycle {}.",
               mc.currentCycle, mc.absoluteCurrentCycle, s.numberOfIntegerMoleculesPerComponent.at(0), mc.random.count,
               mc.currentCycle + 1);
  std::println("Endpoint potential (RASPA units): archived {:.16g}, native {:.16g}, difference {:.6g}.",
               old.at("exactEnergies").at("potentialEnergy").get<double>(), s.runningEnergies.potentialEnergy(),
               s.runningEnergies.potentialEnergy() - old.at("exactEnergies").at("potentialEnergy").get<double>());
  std::println("CBMC dual cutoff: archived {}, native {}; Rosenbluth floor: archived {}, native {}.",
               old.at("forceField").at("useDualCutOff").get<bool>(), s.forceField.settings.useDualCutOff,
               old.at("forceField").at("minimumRosenbluthFactor").get<double>(), s.forceField.settings.minimumRosenbluthFactor);
}
