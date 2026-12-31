module;

module nldft;

import std;

import stringutils;
import hardware_info;
import uint3;
import double3;
import double4;
import system;
import framework;
import forcefield;
import vdwparameters;
import component;
import atom;
import units;
import input_reader;
import structure_input;
import crystal;
import pair_interactions;
import blocking_spheres;
import energy_shared_linear_probe;
import energy_shared_energy_backend;
import energy_backend;
import energy_opencl_backend;
import energy_shared_nldft;

namespace
{
// The van der Waals cut-off taken when the force field leaves it to be chosen ("auto"), the force field's own default.
constexpr double defaultAutomaticCutOffVDW = 12.0;
// The Coulomb cut-off taken when the force field leaves it to be chosen, the force field's own default too.
constexpr double defaultAutomaticCutOffCoulomb = 12.0;

constexpr std::size_t defaultMolecularOrientations = 128;
constexpr std::size_t defaultGridExtent = 128;

uint3 resolveGridSize(const System& system, const NLDFTParameters& parameters)
{
  if (parameters.gridSize.x > 0 && parameters.gridSize.y > 0 && parameters.gridSize.z > 0)
  {
    return parameters.gridSize;
  }
  if (system.forceField.settings.numberOfVDWGridPoints.has_value())
  {
    return system.forceField.settings.numberOfVDWGridPoints.value();
  }
  return uint3(defaultGridExtent, defaultGridExtent, defaultGridExtent);
}

LinearProbe makeProbe(const PairInteractions& interactions, const ForceField& forceField, const Component& component)
{
  // The component's own sites come first: its molecule file is what the user gave, geometry and charges both (a
  // charge there overrides the pseudo-atom's). The built-in shapes are a fallback for a component without sites;
  // they used to be tried first, so a component named N2, CO2, O2, H2 or NO lost its own definition whenever the
  // force field carried the built-in pseudo-atom names, and took the pseudo-atoms' charges.
  if (component.definedAtoms.size() == 1)
  {
    const Atom& atom = component.definedAtoms.front().first;
    if (atom.type >= forceField.pseudoAtoms.size())
    {
      throw std::runtime_error(
          std::format("[NLDFT]: component '{}' has an out-of-range pseudo-atom type {}\n", component.name, atom.type));
    }
    const std::string& siteName = forceField.pseudoAtoms[atom.type].name;
    if (std::optional<LinearProbe> single = LinearProbe::singleSite(interactions, siteName); single.has_value())
    {
      // the charge the component file gives the site, not the pseudo-atom's default
      single->sites.front().charge = atom.charge;
      // The probe is the component, as for a molecule of several sites: its name selects the nitrogen reference
      // (the experimental P0, the BET analysis; 'NLDFTOptions::forProbe') and labels the output files. Left at the
      // name of the pseudo-atom, a one-site nitrogen model whose site is not itself called N2 lost both.
      single->name = component.name;
      return single.value();
    }
  }

  if (component.definedAtoms.size() >= 2)
  {
    double totalMass = 0.0;
    double3 centreOfMass{};
    for (const auto& [atom, mass] : component.definedAtoms)
    {
      centreOfMass += mass * atom.position;
      totalMass += mass;
    }
    if (!(totalMass > 0.0))
    {
      throw std::runtime_error(std::format("[NLDFT]: component '{}' has zero total mass\n", component.name));
    }
    centreOfMass = centreOfMass / totalMass;

    double3 axis{};
    double maxRadiusSquared = 0.0;
    for (const auto& [atom, mass] : component.definedAtoms)
    {
      const double3 delta = atom.position - centreOfMass;
      const double radiusSquared = delta.length_squared();
      if (radiusSquared > maxRadiusSquared)
      {
        maxRadiusSquared = radiusSquared;
        axis = delta;
      }
    }
    if (!(maxRadiusSquared > 0.0))
    {
      throw std::runtime_error(
          std::format("[NLDFT]: component '{}' is not linear (all sites coincide at the centre of mass)\n",
                      component.name));
    }
    axis = axis.normalized();

    LinearProbe probe;
    probe.name = component.name;
    probe.sites.reserve(component.definedAtoms.size());
    for (const auto& [atom, mass] : component.definedAtoms)
    {
      if (atom.type >= forceField.pseudoAtoms.size())
      {
        throw std::runtime_error(std::format("[NLDFT]: component '{}' has an out-of-range pseudo-atom type {}\n",
                                             component.name, atom.type));
      }
      const double3 delta = atom.position - centreOfMass;
      const double offset = double3::dot(delta, axis);
      // the probe is a line of sites: a bent or three-dimensional molecule (water, methane) was projected onto its
      // longest axis without a word, which is another molecule
      if ((delta - offset * axis).length() > 1.0e-3)
      {
        throw std::runtime_error(std::format(
            "[NLDFT]: component '{}' is not linear (site {} lies {:.4f} Å off its axis); the NLDFT probe is a line of "
            "sites\n",
            component.name, forceField.pseudoAtoms[atom.type].name, (delta - offset * axis).length()));
      }
      probe.sites.push_back(
          LinearProbe::Site{atom.type, offset, atom.charge, forceField.pseudoAtoms[atom.type].name});
    }

    // Homogeneous diatomics (and CO2) look the same end-for-end; anything else needs a full sphere.
    probe.headTailSymmetric = true;
    for (const LinearProbe::Site& site : probe.sites)
    {
      const bool matched = std::ranges::any_of(probe.sites, [&](const LinearProbe::Site& other)
                                               {
                                                 return std::abs(other.offset + site.offset) < 1.0e-8 &&
                                                        other.type == site.type &&
                                                        std::abs(other.charge - site.charge) < 1.0e-12;
                                               });
      if (!matched)
      {
        probe.headTailSymmetric = false;
        break;
      }
    }
    return probe;
  }

  if (std::optional<LinearProbe> named = LinearProbe::named(interactions, component.name); named.has_value())
  {
    return named.value();
  }

  if (std::optional<LinearProbe> single = LinearProbe::singleSite(interactions, component.name); single.has_value())
  {
    return single.value();
  }

  throw std::runtime_error(std::format(
      "[NLDFT]: cannot build a linear probe from component '{}' (not a built-in shape, and no usable defined atoms)\n",
      component.name));
}

std::vector<BlockingSphere> blockingSpheresFromComponent(const Component& component)
{
  std::vector<BlockingSphere> spheres;
  spheres.reserve(component.blockingPockets.size());
  for (const double4& pocket : component.blockingPockets)
  {
    spheres.push_back(BlockingSphere{double3(pocket.x, pocket.y, pocket.z), pocket.w});
  }
  return spheres;
}

// The external field and the fluid's attraction are worked out for Lennard-Jones 12-6 pairs of a size and a strength,
// which is all that crosses over from the force field. A pair of another form has a size and a strength too (the
// zero crossing and the well depth of a 9-6 or an exp-6 pair), or none (a Buckingham or a Morse pair): the first was
// evaluated as the 12-6 pair it is not, the second as no interaction at all, without a word. The pairs this driver
// evaluates, a framework atom with a site of the adsorbate and two sites of the adsorbate, are asked to be of the
// form it evaluates.
void requireLennardJonesPairs(const ForceField& forceField, const Framework& framework, const LinearProbe& probe)
{
  std::set<std::size_t> frameworkTypes;
  for (const Atom& atom : framework.unitCellAtoms) frameworkTypes.insert(static_cast<std::size_t>(atom.type));
  std::set<std::size_t> probeTypes;
  for (const auto& site : probe.sites) probeTypes.insert(site.type);
  const auto require = [&](std::size_t a, std::size_t b)
  {
    if (a >= forceField.numberOfPseudoAtoms || b >= forceField.numberOfPseudoAtoms) return;
    const VDWParameters& pair = forceField(a, b);
    if (pair.type == VDWParameters::Type::None || pair.isLennardJonesTwelveSix()) return;
    throw std::runtime_error(std::format(
        "[NLDFT]: the van der Waals interaction of '{}' with '{}' is not a Lennard-Jones 12-6 pair; the classical "
        "density functional evaluates that form only\n",
        forceField.pseudoAtoms[a].name, forceField.pseudoAtoms[b].name));
  };
  for (std::size_t probeType : probeTypes)
  {
    for (std::size_t frameworkType : frameworkTypes) require(frameworkType, probeType);
    for (std::size_t other : probeTypes) require(probeType, other);
  }
}

// The one system of the input. The input reader refuses any other number for this driver; a reader filled in or
// emptied by a program had the first element of an empty list taken, or all systems but the first dropped without a
// word.
System takeSingleSystem(InputReader& reader)
{
  if (reader.systems.size() != 1)
  {
    throw std::runtime_error(
        std::format("[NLDFT]: exactly one system is required, {} were declared\n", reader.systems.size()));
  }
  return std::move(reader.systems.front());
}
}  // namespace

NLDFT::NLDFT(InputReader& reader)
    : system(takeSingleSystem(reader)),
      parameters{.gridSize = reader.nldftGridSize,
                 .numberOfOrientations = reader.nldftNumberOfOrientations,
                 .useGPU = reader.nldftUseGPU,
                 .useElectrostatics = reader.nldftUseElectrostatics,
                 .relativePrecision = reader.nldftRelativePrecision}
{
  reader.systems.clear();

  if (!system.framework.has_value())
  {
    throw std::runtime_error("[NLDFT]: a framework is required (classical DFT needs an external field)\n");
  }
  if (system.components.empty())
  {
    throw std::runtime_error(
        "[NLDFT]: exactly one adsorbate component is required (it is the probe for V_ext / U(r, ω))\n");
  }
  if (system.components.size() != 1)
  {
    throw std::runtime_error(std::format(
        "[NLDFT]: exactly one adsorbate component is required, {} were declared\n", system.components.size()));
  }
}

NLDFT::NLDFT(System systemIn, NLDFTParameters parametersIn)
    : system(std::move(systemIn)), parameters(std::move(parametersIn))
{
  if (!system.framework.has_value())
  {
    throw std::runtime_error("[NLDFT]: a framework is required (classical DFT needs an external field)\n");
  }
  if (system.components.size() != 1)
  {
    throw std::runtime_error(std::format(
        "[NLDFT]: exactly one adsorbate component is required, {} were declared\n", system.components.size()));
  }
}

// Whether the charges of the probe are in the external potential.
bool NLDFT::usesElectrostatics() const
{
  if (!parameters.useElectrostatics.value_or(system.forceField.useCharge)) return false;
  return makeProbe(StructureInput::makeInteractions(system.forceField), system.forceField, system.components.front())
      .isCharged();
}

void NLDFT::run()
{
  setup();
  solve();
  output();
}

void NLDFT::setup()
{
  // The external potential is the van der Waals energy of the probe with the framework, and with charges the Ewald
  // sum of the framework's potential in full. What else the force field asks for has no part in it: it was read, printed
  // in the header, and left out of the isotherm without a word.
  InputReader::validateElectrostatics(system, InputReader::SimulationType::NLDFT);
  if (system.forceField.computePolarization)
  {
    throw std::runtime_error("[NLDFT]: polarization ('ComputePolarization') is not part of the external potential\n");
  }
  if (system.hasExternalField)
  {
    throw std::runtime_error("[NLDFT]: an external field ('ExternalField') is not part of the external potential\n");
  }
  if (usesElectrostatics() &&
      (system.forceField.chargeMethod != ForceField::ChargeMethod::Ewald || system.forceField.omitEwaldFourier))
  {
    throw std::runtime_error(
        "[NLDFT]: the electrostatic potential of the framework is the full Ewald sum: use 'ChargeMethod' \"Ewald\" "
        "without 'OmitEwaldFourier', or leave the charges out with 'NLDFTUseElectrostatics' false\n");
  }

  // An automatic cut-off is half the smallest width of the box, which here is one unit cell: 3.7 A on ferrierite,
  // inside the well of a nitrogen-oxygen pair. That bound is the minimum-image convention's and not this driver's:
  // the energy grid sums the periodic images out to whatever the cut-off is. The van der Waals cut-off left to be
  // chosen is the force field's default instead.
  // So is the Coulomb cut-off left to be chosen. It is where the Ewald sum of the framework's potential is split:
  // the splitting parameter and the largest wave vector are each a number set by the precision divided by the
  // cut-off, and the near half is summed over the periodic images out to the cut-off like the van der Waals energy.
  // The sum is the same wherever it is split, but left at half a small cell it was split at 3.7 A on ferrierite,
  // with a splitting parameter 3.2 times and a count of wave vectors 34 times those of the default, and with a far
  // half that varies as much faster over the grid it is interpolated from.
  const bool automaticVDW = system.forceField.cutOffFrameworkVDWAutomatic;
  const bool automaticCoulomb = system.forceField.cutOffCoulombAutomatic;
  system.forceField.initializeAutomaticCutOff(system.simulationBox);
  if (automaticVDW && system.forceField.cutOffFrameworkVDW < defaultAutomaticCutOffVDW)
  {
    system.forceField.cutOffFrameworkVDW = defaultAutomaticCutOffVDW;
    system.forceField.preComputeCutOffDependentParameters();
  }
  if (automaticCoulomb && system.forceField.cutOffCoulomb < defaultAutomaticCutOffCoulomb)
  {
    // (the Ewald parameters of the force field and its real-space table follow the cut-off in the call below)
    system.forceField.cutOffCoulomb = defaultAutomaticCutOffCoulomb;
  }
  system.forceField.initializeEwaldParameters(system.simulationBox);
  system.computeAutomaticBlockingPockets();

  if (!outputToFiles) return;

  std::filesystem::create_directories("output");
  const std::string fileName =
      std::format("output/output_{}_{}.s0.txt", system.temperature, system.input_pressure);
  stream = std::ofstream(fileName, std::ios::out);

  std::ostream out(stream.rdbuf());
  std::print(out, "{}", system.writeOutputHeader());
  std::print(out, "{}\n", HardwareInfo::writeInfo());
  std::print(out, "{}", Units::printStatus());
  std::print(out, "{}", system.writeSystemStatus());
  std::print(out, "{}", system.forceField.printPseudoAtomStatus());
  std::print(out, "{}", system.forceField.printForceFieldStatus());
  std::print(out, "{}", system.writeComponentStatus());
  std::print(out, "{}", system.writeNumberOfPseudoAtoms());
}

void NLDFT::solve()
{
  const Crystal crystal = StructureInput::makeCrystal(system.framework.value());
  const PairInteractions interactions = StructureInput::makeInteractions(system.forceField);
  const LinearProbe probe = makeProbe(interactions, system.forceField, system.components.front());
  requireLennardJonesPairs(system.forceField, system.framework.value(), probe);
  const std::vector<BlockingSphere> spheres = blockingSpheresFromComponent(system.components.front());

  const uint3 gridSize = resolveGridSize(system, parameters);
  std::size_t orientations = parameters.numberOfOrientations;
  if (orientations == 0)
  {
    orientations = probe.sites.size() > 1 ? defaultMolecularOrientations : 1;
  }

  const bool useElectrostatics = usesElectrostatics();
  const double relativePrecision = parameters.relativePrecision.value_or(system.forceField.EwaldPrecision);

  EnergyBackend backend = parameters.useGPU ? openCLEnergyBackend() : cpuEnergyBackend();

  if (outputToFiles)
  {
    std::ostream out(stream.rdbuf());
    std::print(out, "NLDFT probe: {} ({} site{}, {} orientation{})\n", probe.name, probe.sites.size(),
               probe.sites.size() == 1 ? "" : "s", orientations, orientations == 1 ? "" : "s");
    std::print(out, "NLDFT grid: {}x{}x{}, backend: {}, electrostatics: {}\n", gridSize.x, gridSize.y, gridSize.z,
               backend.name, useElectrostatics ? "on" : "off");
    if (!spheres.empty())
    {
      std::print(out, "NLDFT blocking spheres: {}\n", spheres.size());
    }
    std::print(out, "\n");
  }

  result.writeReport = outputToFiles;
  result.run(backend, interactions, crystal, probe, gridSize, orientations, system.temperature, spheres,
             useElectrostatics, relativePrecision);
}

void NLDFT::output()
{
  if (!outputToFiles) return;

  std::ostream out(stream.rdbuf());
  std::print(out, "NLDFT finished in {:.3f} s\n", result.seconds);
  std::print(out, "  mode: {}\n", result.molecular ? "ρ(r, ω)" : "spherical ρ(r)");
  std::print(out, "  model P0: {} Pa{}\n", result.bulk.saturationPressure,
             result.bulk.experimentalSaturation ? " (experimental N2 table; no bulk loop)" : "");
  std::print(out, "  Henry occupancy at 101325 Pa: {} / cell\n", result.henryMoleculesPerCell);
  if (result.fit.monolayerCapacity > 0.0) std::print(out, "  BET gravimetric area: {} m^2/g (C = {}, n_m = {} / cell, window {}--{})\n",
             result.fit.gravimetricArea, result.fit.cConstant, result.fit.monolayerCapacity, result.fit.windowLow,
             result.fit.windowHigh);
  if (!result.isotherm.empty())
  {
    std::print(out, "  n(x -> 1): {} / cell\n", result.isotherm.back().moleculesPerCell);
  }
  if (result.equilibriumTransition > 0.0)
  {
    std::print(out, "  equilibrium transition to the filled state at x = {}\n", result.equilibriumTransition);
  }
  if (result.unconverged > 0)
  {
    std::print(out, "  unconverged pressure points: {}\n", result.unconverged);
  }
  if (result.pointsWithoutASolution > 0)
  {
    std::print(out, "  WARNING: at {} of {} pressures no profile solved the equation; those points, and a BET fit\n",
               result.pointsWithoutASolution, result.isotherm.size());
    std::print(out, "  whose window reaches them, are not results of the functional\n");
  }
  std::print(out, "\n");
}
