module;

#if !defined(_WIN32)
#include <assert.h>
#endif

module component;

import std;

import partition_function;

import int3;
import simd_quatd;
import double3;
import double3x3;
import randomnumbers;
import archive;
import json;
import cross_links;
import reactive_group;
import units;
import skposcarparser;
import characterset;
import stringutils;
import skparser;
import skstructure;
import skatom;
import skcell;
import skspacegroup;
import forcefield;
import pseudo_atom;
import atom;
import property_lambda_probability_histogram;
import property_widom;
import simulationbox;
import cif_reader;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_cputime;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import inversion_bend_potential;
import out_of_plane_bend_potential;
import torsion_potential;
import bond_bond_potential;
import bond_bend_potential;
import bond_torsion_potential;
import bend_bend_potential;
import bend_torsion_potential;
import cmap_potential;
import van_der_waals_potential;
import coulomb_potential;
import intra_molecular_potentials;
import intra_molecular_exclusions;
import chiral_center;
import cbmc_growth_plan;
import cbmc_flexible_base;
import cbmc_bridge_closure;
import cbmc_torsion_selection;
import vdwparameters;
import blocking_pockets;


namespace
{
/// The masses of the force field's pseudo-atoms by type (Component::pseudoAtomMasses).
std::vector<double> pseudoAtomMassTable(const ForceField &forceField)
{
  std::vector<double> masses;
  masses.reserve(forceField.pseudoAtoms.size());
  for (const PseudoAtom &pseudoAtom : forceField.pseudoAtoms) masses.push_back(pseudoAtom.mass);
  return masses;
}
}  // namespace

// default constructor, needed for binary restart-file
Component::Component() {}

// create Component in 'inputreader.cpp'
Component::Component(Component::Type type, std::size_t componentId, const ForceField &forceField,
                     const std::string &componentName, std::optional<const std::string> fileName,
                     std::size_t numberOfBlocks, std::size_t numberOfLambdaBins,
                     const MCMoveProbabilities &particleProbabilities, std::optional<double> fugacityCoefficient,
                     bool thermodynamicIntegration) noexcept(false)
    : type(type),
      name(componentName),
      filenameData(fileName),
      fugacityCoefficient(fugacityCoefficient),
      lambdaGC(numberOfBlocks, numberOfLambdaBins),
      lambdaGibbs(numberOfBlocks, numberOfLambdaBins),
      lambdaPairSwap(numberOfBlocks, numberOfLambdaBins),
      lambdaPairSwapCB(numberOfBlocks, numberOfLambdaBins),
      lambdaGroupSwap(numberOfBlocks, numberOfLambdaBins),
      lambdaGroupSwapCB(numberOfBlocks, numberOfLambdaBins),
      mc_moves_probabilities(particleProbabilities),
      averageRosenbluthWeights(numberOfBlocks),
      averageGibbsRosenbluthWeights(numberOfBlocks)
{
  // A coefficient handed to the constructor is one that was given. The flag used to stay false here, so that
  // every place that recomputes the coefficients of the components that were not given one (a pressure set
  // afterwards, the replicas of the ladder drivers, the equation of state of the Python interface) replaced
  // the given value, a coefficient of 1 for an ideal gas for instance, by the one of the equation of state.
  fugacityCoefficientGiven = this->fugacityCoefficient.has_value();

  if (filenameData.has_value())
  {
    readComponent(componentId, forceField, filenameData.value());
  }
  lambdaGC.computeDUdlambda = thermodynamicIntegration;

  cbmcMoveStatistics = std::vector<CBMC::InternalMoveStatistics>(definedAtoms.size());
}

// create programmatically an 'adsorbate' component
Component::Component(const ForceField &forceField, std::string componentName, double T_c,
                     double P_c, double w, std::vector<Atom> atomList, const ConnectivityTable &connectivityTable,
                     const Potentials::IntraMolecularPotentials &intraMolecularPotentials, std::size_t numberOfBlocks,
                     std::size_t numberOfLambdaBins, const MCMoveProbabilities &particleProbabilities,
                     std::optional<double> fugacityCoefficient, bool thermodynamicIntegration,
                     std::vector<double4> blockingPockets, std::vector<std::vector<std::size_t>> rigidBodies,
                     double intra14VanDerWaalsScaling, double intra14ChargeChargeScaling) noexcept(false)
    : type(Type::Adsorbate),
      name(componentName),
      criticalTemperature(T_c),
      criticalPressure(P_c),
      acentricFactor(w),
      fugacityCoefficient(fugacityCoefficient),
      connectivityTable(connectivityTable),
      intraMolecularPotentials(intraMolecularPotentials),
      intra14VanDerWaalsScaling(intra14VanDerWaalsScaling),
      intra14ChargeChargeScaling(intra14ChargeChargeScaling),
      lambdaGC(numberOfBlocks, numberOfLambdaBins),
      lambdaGibbs(numberOfBlocks, numberOfLambdaBins),
      lambdaPairSwap(numberOfBlocks, numberOfLambdaBins),
      lambdaPairSwapCB(numberOfBlocks, numberOfLambdaBins),
      lambdaGroupSwap(numberOfBlocks, numberOfLambdaBins),
      lambdaGroupSwapCB(numberOfBlocks, numberOfLambdaBins),
      mc_moves_probabilities(particleProbabilities),
      cbmcMoveStatistics(atomList.size()),
      averageRosenbluthWeights(numberOfBlocks),
      averageGibbsRosenbluthWeights(numberOfBlocks),
      blockingPockets(blockingPockets)
{
  // (a coefficient handed in is one that was given, see the constructor above)
  fugacityCoefficientGiven = this->fugacityCoefficient.has_value();

  totalMass = 0.0;
  netCharge = 0.0;
  for (const Atom &atom : atomList)
  {
    std::size_t atomType = static_cast<std::size_t>(atom.type);
    double mass = forceField.pseudoAtoms[atomType].mass;
    totalMass += mass;
    netCharge += atom.charge;
    definedAtoms.push_back({atom, mass});
  }
  pseudoAtomMasses = pseudoAtomMassTable(forceField);

  // A default-constructed connectivity table (no bonds) must still cover all atoms so the fragment
  // graph can index them.
  if (this->connectivityTable.numberOfBeads != definedAtoms.size())
  {
    this->connectivityTable = ConnectivityTable(definedAtoms.size());
  }

  // Without rigid bodies a programmatic component is flexible when it carries bonded interactions; otherwise it is
  // a single rigid body covering all atoms. With rigid bodies it is partitioned as a molecule file partitions it:
  // the listed atoms move as one unit and every other atom is a flexible fragment of its own.
  if (rigidBodies.empty())
  {
    rigid = intraMolecularPotentials.bonds.empty();
    if (rigid)
    {
      std::vector<std::size_t> wholeMolecule(definedAtoms.size());
      std::iota(wholeMolecule.begin(), wholeMolecule.end(), std::size_t{0});
      rigidBodies.push_back(std::move(wholeMolecule));
    }
  }
  else
  {
    rigid = FragmentGraph::partitionAtoms(definedAtoms.size(), rigidBodies).size() == 1;
  }

  computeRigidProperties();
  lambdaGC.computeDUdlambda = thermodynamicIntegration;

  buildFragmentGraph(rigidBodies);

  // The non-bonded pairs: the supplied pair lists fix the scaling of the pairs they name (a 1-4 pair they omit is
  // excluded by scaling zero, every other omitted pair interacts fully); the exclusions follow from the bond graph.
  buildIntraMolecularNonBondedPairs(forceField);

  // The two ends of a flexible molecule, as a molecule file without 'EndToEndAtoms' and 'RepeatUnits' gets them:
  // the end points of the longest path through the bonds. They were left unset here, so that a flexible molecule
  // built in code had no backbone: its end-to-end distance, backbone and shape analyses and the double-bridging
  // move found nothing to work on, where the same molecule read from a file has them.
  if (!rigid) endToEndAtoms = this->connectivityTable.graphDiameterEndpoints();
}

// read the component from the molecule-file
void Component::readComponent(std::size_t componentId, const ForceField &forceField, const std::string &fileName)
{
  const std::string defaultMoleculeFileName = addExtension(fileName, ".json");

  std::string moleculeFileName = defaultMoleculeFileName;
  if (!std::filesystem::exists(std::filesystem::path{moleculeFileName}))
  {
    const char *env_p = std::getenv("RASPA_DIR");
    if (env_p)
    {
      moleculeFileName = env_p + std::string("/") + defaultMoleculeFileName;
    }
  }

  if (!std::filesystem::exists(moleculeFileName))
  {
    throw std::runtime_error(std::format("[Component reader]: File '{}' not found\n", moleculeFileName));
  }

  std::filesystem::path moleculePathfile = std::filesystem::path(moleculeFileName);
  std::ifstream moleculeStream{moleculePathfile};
  if (!moleculeStream)
  {
    throw std::runtime_error(
        std::format("[Component reader] File '{}' exists, but error opening file\n", moleculeFileName));
  }

  nlohmann::basic_json<nlohmann::raspa_map> parsed_data{};

  try
  {
    parsed_data = nlohmann::json::parse(moleculeStream);
  }
  catch (nlohmann::json::parse_error &ex)
  {
    throw std::runtime_error(std::format("[Component reader]: Parse error of file {} at byte {}\n{}\n",
                                         std::format("{}.json", fileName), ex.byte, ex.what()));
  }

  try
  {
    criticalTemperature = parsed_data.value("CriticalTemperature", 0.0);
  }
  catch (nlohmann::json::exception &ex)
  {
    throw std::runtime_error(
        std::format("[Component reader]: item 'CriticalTemperature' listed as {} must be floating point number\n{}\n",
                    parsed_data["CriticalTemperature"].dump(), ex.what()));
  }

  try
  {
    criticalPressure = parsed_data.value("CriticalPressure", 0.0);
  }
  catch (nlohmann::json::exception &ex)
  {
    throw std::runtime_error(
        std::format("[Component reader]: item 'CriticalPressure' listed as {} must be floating point number\n{}\n",
                    parsed_data["CriticalPressure"].dump(), ex.what()));
  }

  try
  {
    acentricFactor = parsed_data.value("AcentricFactor", 0.0);
  }
  catch (nlohmann::json::exception &ex)
  {
    throw std::runtime_error(
        std::format("[Component reader]: item 'AcentricFactor' listed as {} must be floating point number\n{}\n",
                    parsed_data["AcentricFactor"].dump(), ex.what()));
  }

  if (parsed_data.contains("BlockingPockets"))
  {
    BlockingPockets::Specification specification = BlockingPockets::parse(parsed_data["BlockingPockets"]);
    blockingPockets.insert(blockingPockets.end(), specification.pockets.begin(), specification.pockets.end());
    automaticBlockingPockets = automaticBlockingPockets || specification.automatic;
  }

  if (!parsed_data.contains("PseudoAtoms"))
  {
    throw std::runtime_error(
        std::format("[Component reader]: No pseudo-atoms found [keyword 'PseudoAtoms' missing]\n"));
  }

  std::size_t jsonNumberOfPseudoAtoms = parsed_data["PseudoAtoms"].size();

  definedAtoms.clear();
  definedAtoms.reserve(jsonNumberOfPseudoAtoms);

  if (jsonNumberOfPseudoAtoms == 0)
  {
    throw std::runtime_error(std::format("[Component reader]: key 'PseudoAtoms' empty]\n"));
  }

  for (auto &[_, item] : parsed_data["PseudoAtoms"].items())
  {
    if (!item.is_array())
    {
      throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
    }

    // Each atom is [name, [x, y, z]] or [name, [x, y, z], charge]. The charge of the pseudo-atom in the
    // force field is the default; a third element overrides it for this atom only, so that atoms of one
    // Lennard-Jones type can carry different partial charges (as in protein and DNA force fields).
    if (item.size() != 2 && item.size() != 3)
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an array with two or three elements, "
                      "the pseudo-atom-name, an array with the x,y,z positions, and optionally the charge\n",
                      item.dump()));
    }

    if (!item[0].is_string())
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an string (the name of the pseudo-atom)\n", item[0].dump()));
    }
    std::string pseudoAtomName = item[0].get<std::string>();

    // find atom-type based on read 'atomTypeString'
    std::optional<std::size_t> index = forceField.findPseudoAtom(pseudoAtomName);
    if (!index.has_value())
    {
      throw std::runtime_error(
          std::format("[Component reader]: unknown pseudo-atom '{}', please lookup type in in 'force_field.json'\n",
                      pseudoAtomName));
    }
    std::size_t pseudoAtomType = index.value();

    if (!item[1].is_array())
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an array (with the positions)\n", item[1].dump()));
    }

    if (item[1].size() != 3)
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an array with three elements, "
                      "the x,y,z positions\n",
                      item[1].dump()));
    }

    std::vector<double> position{};
    try
    {
      position = item[1].is_array() ? item[1].get<std::vector<double>>() : std::vector<double>{};
    }
    catch (nlohmann::json::exception &ex)
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be array of three floating point numbers \n{}\n",
                      item[1].dump(), ex.what()));
    }

    double mass = forceField.pseudoAtoms[pseudoAtomType].mass;
    double charge = forceField.pseudoAtoms[pseudoAtomType].charge;
    if (item.size() == 2 && pseudoAtomType < forceField.declaredCharge.size() &&
        !forceField.declaredCharge[pseudoAtomType])
      missingChargeType = pseudoAtomType;
    if (item.size() == 3)
    {
      if (!item[2].is_number())
      {
        throw std::runtime_error(
            std::format("[Component reader]: item {} must be a number (the charge of the atom)\n", item[2].dump()));
      }
      charge = item[2].get<double>();
    }
    double scaling = 1.0;

    definedAtoms.push_back(
        {Atom(double3(position[0], position[1], position[2]), charge, scaling, 0,
              static_cast<std::uint16_t>(pseudoAtomType), static_cast<std::uint8_t>(componentId), 0, 0),
         mass});
  }

  if (parsed_data.contains("StartingBead"))
  {
    if (!parsed_data["StartingBead"].is_number_integer())
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an integer\n", parsed_data["StartingBead"].dump()));
    }

    // zero-based: CBMC grows the molecule from this atom, and an index past the atoms read past the molecule
    std::int64_t starting_bead = parsed_data["StartingBead"].get<std::int64_t>();
    if (starting_bead < 0 || static_cast<std::size_t>(starting_bead) >= definedAtoms.size())
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'StartingBead' {} is outside the molecule of {} atoms (atoms are counted from 0)\n",
          starting_bead, definedAtoms.size()));
    }
    startingBead = static_cast<std::size_t>(starting_bead);
  }

  totalMass = 0.0;
  netCharge = 0.0;
  for (auto [atom, mass] : definedAtoms)
  {
    totalMass += mass;
    netCharge += atom.charge;
  }
  pseudoAtomMasses = pseudoAtomMassTable(forceField);

  connectivityTable = readConnectivityTable(definedAtoms.size(), parsed_data);

  // New molecule schema: a molecule is described by its 'Connectivity' and an optional list of
  // 'RigidBodies' (each a list of atom indices that move as one rigid unit). Every atom not listed in
  // a rigid body is a single-atom (flexible) fragment. A molecule with no bonds and no explicitly
  // listed rigid body is a single rigid body covering all atoms (the common rigid-adsorbate case).
  std::vector<std::vector<std::size_t>> rigidBodies = readRigidBodies(parsed_data);
  bool hasBonds = !connectivityTable.findAllBonds().empty();
  if (rigidBodies.empty() && !hasBonds)
  {
    std::vector<std::size_t> wholeMolecule(definedAtoms.size());
    std::iota(wholeMolecule.begin(), wholeMolecule.end(), std::size_t{0});
    rigidBodies.push_back(std::move(wholeMolecule));
  }

  std::vector<std::vector<std::size_t>> partition =
      FragmentGraph::partitionAtoms(definedAtoms.size(), rigidBodies);

  // Fully rigid molecule when the whole molecule collapses into a single fragment; otherwise the
  // molecule is flexible or semi-flexible and its internal potentials are sampled during growth.
  rigid = partition.size() == 1;

  bondDipoles = readBondDipoles(parsed_data, definedAtoms.size());
  // Flexible templates can contain placeholder coordinates until growth builds the molecule.
  if (rigid)
    for (const auto& d : bondDipoles)
      if ((definedAtoms[d.B].first.position - definedAtoms[d.A].first.position).length_squared() == 0.0)
        throw std::runtime_error("Coincident BondDipoles endpoints");

  computeRigidProperties();

  reactiveSites = readReactiveSites(parsed_data);
  reactiveGroups = readReactiveGroups(parsed_data);

  if (!rigid)
  {
    // Read the intramolecular potentials before building the fragment graph filter is applied: the
    // bond/bend/torsion readers use 'fragmentGraph' to skip interactions that lie entirely inside a
    // single rigid fragment (their geometry is fixed), so build the graph first.
    buildFragmentGraph(rigidBodies);

    intraMolecularPotentials.bonds = readBondPotentials(forceField, parsed_data);
    intraMolecularPotentials.bends = readBendPotentials(forceField, parsed_data);
    intraMolecularPotentials.torsions = readTorsionPotentials(forceField, parsed_data);
    intraMolecularPotentials.ureyBradleys = readUreyBradleyPotentials(parsed_data);
    intraMolecularPotentials.inversionBends = readInversionBendPotentials(parsed_data);
    intraMolecularPotentials.outOfPlaneBends = readOutOfPlaneBendPotentials(parsed_data);
    intraMolecularPotentials.improperTorsions = readImproperTorsionPotentials(parsed_data);
    intraMolecularPotentials.bondBonds = readBondBondPotentials(parsed_data);
    intraMolecularPotentials.bondBends = readBondBendPotentials(parsed_data);
    intraMolecularPotentials.bondTorsions = readBondTorsionPotentials(parsed_data);
    intraMolecularPotentials.bendBends = readBendBendPotentials(parsed_data);
    intraMolecularPotentials.bendTorsions = readBendTorsionPotentials(parsed_data);
    readCMAPPotentials(forceField, parsed_data);
    intra14VanDerWaalsScaling = readIntra14Scaling(parsed_data, "Intra14VanDerWaalsScalingValue");
    intra14ChargeChargeScaling = readIntra14Scaling(parsed_data, "Intra14ChargeChargeScalingValue");
    buildIntraMolecularNonBondedPairs(forceField);
    intraMolecularPotentials.chiralCenters = readChiralCenters(parsed_data);

    // the fragment graph was built before the potentials were read: the FIXED terms are known only now
    buildDistanceConstraints();

    partialReinsertionFixedAtoms = readPartialReinsertionFixedAtoms(parsed_data);
    repeatUnits = readRepeatUnits(parsed_data);
    endToEndAtoms = determineEndToEndAtoms(parsed_data);

    // Whether an atom lies in a cyclic cluster (a flexible ring): its fragment maps to a cluster id.
    auto cyclicClusterOf = [&](std::size_t atom) -> std::optional<std::size_t>
    { return fragmentGraph.fragmentCyclicClusterIds[fragmentGraph.atomFragmentIds[atom]]; };

    // Parse-time validation: inside a ring, the reference coordinates of a Fixed bond are
    // load-bearing. Acyclic growth regenerates a fixed bond at its exact length every placement, but
    // ring-closure growth takes the ring geometry from the reference conformation and afterwards only
    // applies constraint-preserving rotations -- which preserve whatever length the reference has.
    // Since a Fixed bond carries no energy, a violated reference length is never corrected and every
    // sampled configuration silently inherits it, so reject it here instead.
    for (const BondPotential &bond : intraMolecularPotentials.bonds)
    {
      if (bond.type != BondType::Fixed) continue;
      std::size_t atomA = bond.identifiers[0];
      std::size_t atomB = bond.identifiers[1];
      // Only bonds inside one cyclic cluster matter; two nullopts compare equal, so exclude those first.
      if (!cyclicClusterOf(atomA).has_value() || cyclicClusterOf(atomA) != cyclicClusterOf(atomB)) continue;
      double referenceLength = (atoms[atomA].position - atoms[atomB].position).length();
      if (std::abs(referenceLength - bond.parameters[0]) > 1e-3)
      {
        throw std::runtime_error(std::format(
            "[Component reader]: component '{}': FIXED ring bond {}-{} has length {:.6f} Å in the reference "
            "coordinates but declares a fixed length of {:g} Å. Ring geometry is taken from the reference "
            "coordinates and a FIXED bond is never re-imposed, so the reference must satisfy it; adjust the "
            "'pseudoAtoms' coordinates.\n",
            name, atomA, atomB, referenceLength, bond.parameters[0]));
      }
    }

    // Parse-time diagnostic: a flexible ring atom pinned by three or more Fixed bonds. Fixed bonds
    // are holonomic constraints carrying no energy, so the ring-closure Monte Carlo may only move
    // such an atom by rotations about its fixed neighbours; with one or two fixed bonds a sphere or
    // circle of freedom remains, but with three or more no single-atom rotation exists. The
    // constraints stay satisfied, but the atom is frozen at its as-grown position relative to the
    // ring and its conformational degree of freedom is never sampled (this typically occurs at
    // fused-ring junctions where every ring bond is declared FIXED).
    std::vector<std::size_t> fixedBondCounts(definedAtoms.size(), 0uz);
    for (const BondPotential &bond : intraMolecularPotentials.bonds)
    {
      if (bond.type != BondType::Fixed) continue;
      ++fixedBondCounts[bond.identifiers[0]];
      ++fixedBondCounts[bond.identifiers[1]];
    }
    for (const std::vector<std::size_t> &cluster : fragmentGraph.cyclicClusters)
    {
      for (std::size_t atom : cluster)
      {
        if (fragmentGraph.fragments[fragmentGraph.atomFragmentIds[atom]].isRigidBody()) continue;
        if (fixedBondCounts[atom] < 3) continue;
        std::print(std::cerr,
                   "[Component reader]: warning: component '{}': flexible ring atom {} has {} FIXED bonds; its "
                   "position is fully constrained, so ring Monte-Carlo cannot move it and its conformation is not "
                   "sampled. Consider stiff HARMONIC bonds or a rigid body instead.\n",
                   name, atom, fixedBondCounts[atom]);
      }
    }
  }
  else
  {
    buildFragmentGraph(rigidBodies);
    buildIntraMolecularNonBondedPairs(forceField);
  }

  // Warm the growth-plan cache for the placed sets used during the simulation: full growth from the
  // starting bead and every partial-reinsertion fixed set. A plan lists the non-bonded pairs of every growth
  // step (their number grows with the square of the molecule size), so a component whose moves cannot grow it
  // builds its plans on first use only (an MD-only protein never pays for them).
  if (definedAtoms.size() > 1 && mayUseGrowthPlans())
  {
    growthPlan({startingBead});
    for (const std::vector<std::size_t> &fixedAtoms : partialReinsertionFixedAtoms)
    {
      growthPlan(fixedAtoms);
    }

    // Parse-time diagnostic: growth steps that can only be grown with the engine's default geometry
    // (a bonded pair without a bond potential, a rigid junction without its bend). Reported once per
    // distinct message, since the partial plans repeat the steps of the full plan.
    std::set<std::string> reported{};
    for (const auto &[placed, plan] : growthPlanCache)
    {
      for (const std::string &warning : CBMC::growthPlanDefaultGeometryWarnings(plan))
      {
        if (!reported.insert(warning).second) continue;
        std::print(std::cerr, "[Component reader]: warning: component '{}': {}\n", name, warning);
      }
    }
  }
}

void Component::scaleSoluteHamiltonian(double lambda)
{
  const double sqrtLambda = std::sqrt(lambda);
  // a computed ideal-gas Rosenbluth weight is that of the Hamiltonian it was computed for: computed again for the
  // scaled one (a weight that was given is kept)
  if (idealGasRosenbluthWeightEstimate.has_value())
  {
    idealGasRosenbluthWeight.reset();
    idealGasRosenbluthWeightEstimate.reset();
  }
  for (Atom &atom : atoms)
  {
    atom.charge *= sqrtLambda;
  }
  for (auto &[atom, mass] : definedAtoms)
  {
    atom.charge *= sqrtLambda;
  }
  for (auto& dipole : bondDipoles) dipole.magnitude *= sqrtLambda;
  netCharge *= sqrtLambda;
  intraMolecularPotentials.scaleEnergy(lambda);

  // The conformations of the isolated molecule that are kept carry atoms of their own: the warm chain of
  // 'System::equilibratedIdealGasConformation' is advanced in place and hands its atoms (with their charges) to
  // the insertions that draw a conformation. Left at the charges of the previous lambda, molecules entered the
  // box with unscaled charges.
  for (Atom &atom : grownIdealGasAtoms) atom.charge *= sqrtLambda;
  for (std::vector<Atom> &conformation : conformationReservoir)
  {
    for (Atom &atom : conformation) atom.charge *= sqrtLambda;
  }
  for (std::vector<Atom> &conformation : recoilReferenceConformations)
  {
    for (Atom &atom : conformation) atom.charge *= sqrtLambda;
  }

  // Growth plans copy the intramolecular potentials, and the recoil cache stores energies evaluated
  // from those copies. Both were built at the previous lambda.
  growthPlanCache.clear();
  baseCouplingConstantsMemo.clear();
  closureGuideMemo.clear();
  lookaheadGuideMemo.clear();
  recoilReferenceStepEnergiesCache.clear();
}

std::vector<std::vector<std::size_t>> Component::readRigidBodies(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<std::vector<std::size_t>> rigidBodies{};

  if (!parsed_data.contains("RigidBodies"))
  {
    return rigidBodies;
  }

  if (!parsed_data["RigidBodies"].is_array())
  {
    throw std::runtime_error(std::format("[Component reader]: 'RigidBodies' must be an array of atom-index lists\n"));
  }

  std::size_t numberOfBeads = definedAtoms.size();
  for (auto &[_, item] : parsed_data["RigidBodies"].items())
  {
    if (!item.is_array())
    {
      throw std::runtime_error(
          std::format("[Component reader]: each entry of 'RigidBodies' must be an array of atom indices\n"));
    }

    std::vector<std::size_t> bodyAtoms = item.get<std::vector<std::size_t>>();
    if (bodyAtoms.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Component reader]: a rigid body must contain at least two atoms\n"));
    }

    for (std::size_t atom : bodyAtoms)
    {
      if (atom >= numberOfBeads)
      {
        throw std::runtime_error(std::format(
            "[Component reader]: rigid-body atom index {} out of range (molecule has {} atoms)\n", atom,
            numberOfBeads));
      }
    }

    // A rigid body must be a connected subgraph of the connectivity table (its atoms move together
    // as one body, so they must be bonded into one piece).
    if (!connectivityTable.checkIsConnectedSubgraph(bodyAtoms))
    {
      std::stringstream result{};
      std::copy(bodyAtoms.begin(), bodyAtoms.end(), std::ostream_iterator<std::size_t>(result, " "));
      throw std::runtime_error(
          std::format("[Component reader]: rigid body ({}) is not a connected subgraph\n", result.str()));
    }

    rigidBodies.push_back(std::move(bodyAtoms));
  }

  return rigidBodies;
}

void Component::setStartingBead(std::size_t bead)
{
  if (bead >= definedAtoms.size())
  {
    throw std::runtime_error(std::format("[Component]: 'StartingBead' {} of '{}' is outside the molecule of {} atoms\n",
                                         bead, name, definedAtoms.size()));
  }
  startingBead = bead;
  if (rigid) return;

  // the fragment graph is rooted at the starting bead: rebuild it from the rigid bodies it was built from
  std::vector<std::vector<std::size_t>> rigidBodies;
  for (const Fragment& fragment : fragmentGraph.fragments)
  {
    if (fragment.isRigidBody()) rigidBodies.push_back(fragment.atoms);
  }
  buildFragmentGraph(rigidBodies);
}

void Component::buildFragmentGraph(const std::vector<std::vector<std::size_t>> &rigidBodies)
{
  // The topology changes, so any cached growth plans and the data derived from them are stale.
  growthPlanCache.clear();
  baseCouplingConstantsMemo.clear();
  closureGuideMemo.clear();
  lookaheadGuideMemo.clear();
  recoilReferenceStepEnergiesCache.clear();

  std::size_t numberOfBeads = definedAtoms.size();

  std::vector<std::vector<std::size_t>> partition = FragmentGraph::partitionAtoms(numberOfBeads, rigidBodies);

  // Reference geometry and per-atom masses used to compute the rigid-body body frames. 'atoms' is the
  // reference geometry (already in the whole-molecule principal frame) the CBMC growth places
  // fragments from, so the body-fixed positions match the offsets it produces.
  std::vector<double3> referencePositions(numberOfBeads);
  std::vector<double> masses(numberOfBeads);
  for (std::size_t i = 0; i != numberOfBeads; ++i)
  {
    referencePositions[i] = atoms[i].position;
    masses[i] = definedAtoms[i].second;
  }

  fragmentGraph.build(connectivityTable, partition, startingBead, referencePositions, masses);

  // the degrees of freedom of the molecule follow from the fragments and from the distance constraints
  buildDistanceConstraints();
}

namespace
{
using DistanceConstraint = Component::DistanceConstraint;

// The rank of the Jacobian of the distance constraints at the positions given: one row per constraint, the unit
// vector between its two atoms in the columns of the one and its opposite in those of the other. By elimination
// with full pivoting; a pivot below 1e-6 of the largest ends it.
std::size_t jacobianRank(std::span<const double3> positions, std::span<const DistanceConstraint> constraints)
{
  const std::size_t rows = constraints.size();
  const std::size_t columns = 3 * positions.size();
  std::vector<double> matrix(rows * columns, 0.0);
  for (std::size_t k = 0; k != rows; ++k)
  {
    const double3 direction = (positions[constraints[k].a] - positions[constraints[k].b]).normalized();
    for (std::size_t axis = 0; axis != 3; ++axis)
    {
      const double value = axis == 0 ? direction.x : axis == 1 ? direction.y : direction.z;
      matrix[k * columns + 3 * constraints[k].a + axis] = value;
      matrix[k * columns + 3 * constraints[k].b + axis] = -value;
    }
  }

  std::size_t rank{};
  double largest{};
  for (; rank != std::min(rows, columns); ++rank)
  {
    std::size_t pivotRow = rank, pivotColumn = rank;
    double pivot{};
    for (std::size_t i = rank; i != rows; ++i)
    {
      for (std::size_t j = rank; j != columns; ++j)
      {
        if (std::abs(matrix[i * columns + j]) > pivot)
        {
          pivot = std::abs(matrix[i * columns + j]);
          pivotRow = i;
          pivotColumn = j;
        }
      }
    }
    if (rank == 0) largest = pivot;
    if (!(pivot > 1.0e-6 * largest) || pivot == 0.0) break;
    for (std::size_t j = 0; j != columns; ++j) std::swap(matrix[rank * columns + j], matrix[pivotRow * columns + j]);
    for (std::size_t i = 0; i != rows; ++i) std::swap(matrix[i * columns + rank], matrix[i * columns + pivotColumn]);
    for (std::size_t i = rank + 1; i != rows; ++i)
    {
      const double factor = matrix[i * columns + rank] / matrix[rank * columns + rank];
      if (factor == 0.0) continue;
      for (std::size_t j = rank; j != columns; ++j) matrix[i * columns + j] -= factor * matrix[rank * columns + j];
    }
  }
  return rank;
}

bool satisfied(std::span<const double3> positions, std::span<const DistanceConstraint> constraints, double tolerance)
{
  return std::ranges::all_of(constraints, [&](const DistanceConstraint &constraint)
  {
    const double length = (positions[constraint.a] - positions[constraint.b]).length();
    return std::abs(length - constraint.length) <= tolerance * constraint.length;
  });
}

// A conformation of 'numberOfAtoms' atoms that satisfies the constraints, with nothing special about it (not
// planar, not collinear): the atoms are laid out along a spanning tree of the constraints at their lengths, in
// directions drawn from 'seed', and the remaining constraints are then imposed by moving the two atoms of each
// along their separation until all hold. Only the constrained distances are set: the rank of the constraints does
// not depend on the coordinates they leave free. Nullopt when the iteration does not arrive.
std::optional<std::vector<double3>> genericConformation(std::size_t numberOfAtoms,
                                                        std::span<const DistanceConstraint> constraints,
                                                        std::uint64_t seed)
{
  std::mt19937_64 generator(seed);
  const auto uniform = [&]() { return static_cast<double>(generator() >> 11) * 0x1.0p-53; };
  const auto direction = [&]()
  {
    const double cosTheta = 2.0 * uniform() - 1.0;
    const double sinTheta = std::sqrt(std::max(0.0, 1.0 - cosTheta * cosTheta));
    const double phi = 2.0 * std::numbers::pi * uniform();
    return double3(sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta);
  };

  std::vector<double3> positions(numberOfAtoms);
  std::vector<bool> placed(numberOfAtoms, false);
  for (std::size_t start = 0; start != numberOfAtoms; ++start)
  {
    if (placed[start]) continue;
    placed[start] = true;
    std::vector<std::size_t> stack{start};
    while (!stack.empty())
    {
      const std::size_t current = stack.back();
      stack.pop_back();
      for (const DistanceConstraint &constraint : constraints)
      {
        if (constraint.a != current && constraint.b != current) continue;
        const std::size_t other = constraint.a == current ? constraint.b : constraint.a;
        if (placed[other]) continue;
        positions[other] = positions[current] + constraint.length * direction();
        placed[other] = true;
        stack.push_back(other);
      }
    }
  }

  for (std::size_t sweep = 0; sweep != 20000; ++sweep)
  {
    if (satisfied(positions, constraints, 1.0e-10)) return positions;
    for (const DistanceConstraint &constraint : constraints)
    {
      double3 separation = positions[constraint.a] - positions[constraint.b];
      double length = separation.length();
      if (!(length > 1.0e-8 * constraint.length))
      {
        separation = constraint.length * direction();
        length = constraint.length;
      }
      const double3 shift = (0.5 * (constraint.length - length) / length) * separation;
      positions[constraint.a] += shift;
      positions[constraint.b] -= shift;
    }
  }
  return std::nullopt;
}

// The number of independent constraints among those of one connected group of 'reference.size()' atoms, the number
// of degrees of freedom they remove. Constraints without a closed loop are always independent. With loops some may
// repeat what the others already fix (a group of n atoms is rigid with 3n - 6 of them): the count is then the rank
// of their Jacobian, the same at all but special conformations, taken as the largest over a few generic ones and
// over the reference positions when these satisfy the constraints (those of a ring have to). Where no conformation
// is found, and for a group too large for the elimination, every constraint counts up to the rigid limit.
std::size_t independentConstraints(std::span<const double3> reference, std::span<const DistanceConstraint> constraints)
{
  const std::size_t numberOfAtoms = reference.size();
  if (constraints.size() + 1 <= numberOfAtoms) return constraints.size();

  const std::size_t rigidLimit = numberOfAtoms == 2 ? 1 : 3 * numberOfAtoms - 6;
  const std::size_t counted = std::min(constraints.size(), rigidLimit);
  if (numberOfAtoms > 128) return counted;

  std::optional<std::size_t> rank{};
  if (satisfied(reference, constraints, 1.0e-6)) rank = jacobianRank(reference, constraints);
  for (std::uint64_t seed = 1; seed != 5; ++seed)
  {
    const std::optional<std::vector<double3>> positions = genericConformation(numberOfAtoms, constraints, seed);
    if (!positions.has_value()) continue;
    rank = std::max(rank.value_or(0), jacobianRank(*positions, constraints));
  }
  return rank.value_or(counted);
}
}  // namespace

void Component::buildDistanceConstraints()
{
  distanceConstraints.clear();
  unsupportedDynamicsConstraints.clear();
  numberOfConstrainedDegreesOfFreedom = 0;
  // a rigid molecule is one rigid body: its degrees of freedom are set by 'computeRigidProperties'
  if (rigid) return;

  const std::size_t numberOfBeads = definedAtoms.size();

  // Terms whose atoms all lie in one rigid fragment are held by the rigid body. A term between a rigid fragment and
  // an atom outside it would couple the constraint to the rigid-body motion, which SHAKE on atoms cannot do.
  const auto insideOneRigidFragment = [&](std::span<const std::size_t> ids)
  {
    const std::optional<std::size_t> first = rigidFragmentContaining(ids[0]);
    if (!first.has_value()) return false;
    return std::ranges::all_of(ids, [&](std::size_t id) { return rigidFragmentContaining(id) == first; });
  };
  const auto touchesRigidFragment = [&](std::span<const std::size_t> ids)
  { return std::ranges::any_of(ids, [&](std::size_t id) { return rigidFragmentContaining(id).has_value(); }); };
  const auto find = [&](std::size_t a, std::size_t b) -> const DistanceConstraint *
  {
    for (const DistanceConstraint &constraint : distanceConstraints)
    {
      if ((constraint.a == a && constraint.b == b) || (constraint.a == b && constraint.b == a)) return &constraint;
    }
    return nullptr;
  };
  const auto add = [&](std::size_t a, std::size_t b, double length, const std::string &description)
  {
    if (const DistanceConstraint *present = find(a, b))
    {
      if (std::abs(present->length - length) > 1.0e-6 * std::max(1.0, length))
      {
        unsupportedDynamicsConstraints.push_back(std::format(
            "{} asks for a distance of {:g} Å between atoms {} and {}, another fixed term for {:g} Å", description,
            length, a, b, present->length));
      }
      return;
    }
    if (!(length > 0.0))
    {
      unsupportedDynamicsConstraints.push_back(std::format("{} has no positive length", description));
      return;
    }
    distanceConstraints.push_back({a, b, length});
  };

  for (const BondPotential &bond : intraMolecularPotentials.bonds)
  {
    if (bond.type != BondType::Fixed) continue;
    if (insideOneRigidFragment(bond.identifiers)) continue;
    const std::string description = std::format("the FIXED bond {}-{}", bond.identifiers[0], bond.identifiers[1]);
    if (touchesRigidFragment(bond.identifiers))
    {
      unsupportedDynamicsConstraints.push_back(description + " joins a rigid group to an atom outside it");
      continue;
    }
    add(bond.identifiers[0], bond.identifiers[1], bond.parameters[0], description);
  }

  // A fixed angle is a distance constraint only when its two arms are: the 1-3 distance then closes the triangle.
  for (const BendPotential &bend : intraMolecularPotentials.bends)
  {
    if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
    if (insideOneRigidFragment(bend.identifiers)) continue;
    const std::string description =
        std::format("the {} bend {}-{}-{}", bend.type == BendType::Fixed ? "FIXED" : "RIGID", bend.identifiers[0],
                    bend.identifiers[1], bend.identifiers[2]);
    if (touchesRigidFragment(bend.identifiers))
    {
      unsupportedDynamicsConstraints.push_back(description + " joins a rigid group to an atom outside it");
      continue;
    }
    const DistanceConstraint *first = find(bend.identifiers[0], bend.identifiers[1]);
    const DistanceConstraint *second = find(bend.identifiers[1], bend.identifiers[2]);
    if (first == nullptr || second == nullptr)
    {
      unsupportedDynamicsConstraints.push_back(
          description + " has an arm that is not a FIXED bond (an angle constraint, not a distance)");
      continue;
    }
    // Three atoms in a line (an angle of 180 degrees, as in a linear triatomic, or of 0) are not held by their
    // three distances: to first order the 1-3 distance is the sum or the difference of the two bonds and constrains
    // nothing more, and no correction along the line brings the middle atom back onto it. SHAKE did not converge on
    // such a molecule, and the rank of its constraints counted seven degrees of freedom for a body that has five.
    if (!(std::abs(std::sin(bend.parameters[0])) > 1.0e-6))
    {
      unsupportedDynamicsConstraints.push_back(
          description + " is straight: distances between flexible atoms do not hold three atoms in a line");
      continue;
    }
    const double a = first->length;
    const double b = second->length;
    const double squared = a * a + b * b - 2.0 * a * b * std::cos(bend.parameters[0]);
    add(bend.identifiers[0], bend.identifiers[2], std::sqrt(std::max(0.0, squared)), description);
  }

  for (const UreyBradleyPotential &ureyBradley : intraMolecularPotentials.ureyBradleys)
  {
    if (ureyBradley.type != UreyBradleyType::Fixed) continue;
    if (insideOneRigidFragment(ureyBradley.identifiers)) continue;
    // (a fixed bend or bond between the same two atoms already holds the distance: 'add' leaves the term out when
    // the two agree, and refuses it when they ask for different lengths, which went unnoticed before)
    const std::string description =
        std::format("the FIXED Urey-Bradley distance {}-{}", ureyBradley.identifiers[0], ureyBradley.identifiers[1]);
    if (touchesRigidFragment(ureyBradley.identifiers))
    {
      unsupportedDynamicsConstraints.push_back(description + " joins a rigid group to an atom outside it");
      continue;
    }
    add(ureyBradley.identifiers[0], ureyBradley.identifiers[1], ureyBradley.parameters[0], description);
  }

  const auto fixedTorsions = [&](const std::vector<TorsionPotential> &torsions, std::string_view kind)
  {
    for (const TorsionPotential &torsion : torsions)
    {
      if (torsion.type != TorsionType::Fixed) continue;
      if (insideOneRigidFragment(torsion.identifiers)) continue;
      unsupportedDynamicsConstraints.push_back(
          std::format("the FIXED {} {}-{}-{}-{} is a dihedral-angle constraint, not a distance", kind,
                      torsion.identifiers[0], torsion.identifiers[1], torsion.identifiers[2], torsion.identifiers[3]));
    }
  };
  fixedTorsions(intraMolecularPotentials.torsions, "torsion");
  fixedTorsions(intraMolecularPotentials.improperTorsions, "improper torsion");

  // The degrees of freedom the constraints remove: the rank of their Jacobian, taken per connected group of
  // constrained atoms (see 'independentConstraints').
  std::vector<std::size_t> group(numberOfBeads);
  std::iota(group.begin(), group.end(), std::size_t{0});
  const auto root = [&](std::size_t atom)
  {
    while (group[atom] != atom) atom = group[atom] = group[group[atom]];
    return atom;
  };
  for (const DistanceConstraint &constraint : distanceConstraints) group[root(constraint.a)] = root(constraint.b);
  std::map<std::size_t, std::vector<DistanceConstraint>> constraintsOfGroup;
  for (const DistanceConstraint &constraint : distanceConstraints)
  {
    constraintsOfGroup[root(constraint.a)].push_back(constraint);
  }
  for (const auto &[groupRoot, constraints] : constraintsOfGroup)
  {
    // the atoms of the group, numbered in the order of the molecule, and their reference positions
    std::vector<std::size_t> localIndex(numberOfBeads, numberOfBeads);
    std::vector<double3> reference;
    for (std::size_t atom = 0; atom != numberOfBeads; ++atom)
    {
      if (root(atom) != groupRoot) continue;
      localIndex[atom] = reference.size();
      reference.push_back(atom < atoms.size() ? atoms[atom].position : double3{});
    }
    std::vector<DistanceConstraint> local;
    for (const DistanceConstraint &constraint : constraints)
    {
      local.push_back({localIndex[constraint.a], localIndex[constraint.b], constraint.length});
    }
    numberOfConstrainedDegreesOfFreedom += independentConstraints(reference, local);
  }

  // A semi-flexible molecule is integrated as a set of rigid-body fragments (each contributing three
  // center-of-mass translations plus its rotational degrees of freedom) together with per-atom
  // Cartesian degrees of freedom for every single-atom (flexible) fragment; a flexible molecule has the
  // Cartesian degrees of freedom of its atoms.
  std::size_t rigidFragmentAtoms{};
  std::size_t rotationalDof{};
  for (const Fragment &fragment : fragmentGraph.fragments)
  {
    if (!fragment.isRigidBody()) continue;
    rigidFragmentAtoms += fragment.atoms.size();
    rotationalDof += fragment.rotationalDegreesOfFreedom;
  }
  const std::size_t flexibleAtoms = numberOfBeads - std::min(numberOfBeads, rigidFragmentAtoms);
  const std::size_t unconstrained = 3 * flexibleAtoms + 3 * fragmentGraph.numberOfRigidFragments();
  translationalDegreesOfFreedom = unconstrained - std::min(unconstrained, numberOfConstrainedDegreesOfFreedom);
  rotationalDegreesOfFreedom = rotationalDof;
}

void Component::requireSupportedDynamicsConstraints() const
{
  if (unsupportedDynamicsConstraints.empty()) return;
  std::string list;
  for (const std::string &item : unsupportedDynamicsConstraints) list += std::format("  - {}\n", item);
  throw std::runtime_error(std::format(
      "[Molecular dynamics]: component '{}' has FIXED or RIGID terms that the dynamics cannot hold as constraints "
      "(SHAKE/RATTLE holds distances between flexible atoms: FIXED bonds, FIXED Urey-Bradley distances, and FIXED "
      "or RIGID bends between two FIXED bonds):\n{}Use stiff potentials for these terms, or make the atoms one "
      "rigid group.\n",
      name, list));
}

bool Component::mayUseGrowthPlans() const
{
  if (!partialReinsertionFixedAtoms.empty() || !reactiveSites.empty()) return true;
  // the moves that never grow a molecule through a plan; every other configured move may
  static constexpr std::array<Move::Types, 16> nonGrowthMoves{
      Move::Types::Translation,          Move::Types::RandomTranslation,
      Move::Types::Rotation,             Move::Types::RandomRotation,
      Move::Types::TranslationSmartMC,   Move::Types::TranslationSmartMCAll,
      Move::Types::RotationSmartMC,      Move::Types::RotationSmartMCAll,
      Move::Types::TranslationRotationSmartMC,
      Move::Types::VolumeChange,         Move::Types::AnisotropicVolumeChange,
      Move::Types::GibbsVolume,          Move::Types::ParallelTempering,
      Move::Types::HybridMC,             Move::Types::TetheredProtonHop,
      Move::Types::BeadDisplacement};
  for (std::size_t move = 0; move < std::to_underlying(Move::Types::Count); ++move)
  {
    if (mc_moves_probabilities.getProbability(static_cast<Move::Types>(move)) <= 0.0) continue;
    if (std::ranges::find(nonGrowthMoves, static_cast<Move::Types>(move)) == nonGrowthMoves.end()) return true;
  }
  return false;
}

const std::vector<CBMC::GrowStep> &Component::growthPlan(const std::vector<std::size_t> &beadsAlreadyPlaced) const
{
  auto it = growthPlanCache.find(beadsAlreadyPlaced);
  if (it == growthPlanCache.end())
  {
    it = growthPlanCache
             .emplace(beadsAlreadyPlaced, CBMC::buildGrowthPlan(connectivityTable, fragmentGraph,
                                                                intraMolecularPotentials, beadsAlreadyPlaced))
             .first;
    if (growthPlanBeta.has_value())
    {
      CBMC::prepareBaseCouplingConstants(growthPlanBeta.value(), atoms.size(), it->second, baseCouplingConstantsMemo);
      CBMC::prepareClosureGuides(growthPlanBeta.value(), it->second, closureGuideMemo);
      CBMC::prepareLookaheadGuides(growthPlanBeta.value(), it->second, lookaheadGuideMemo);
    }
  }
  return it->second;
}

void Component::prepareGrowthPlans(double beta) const
{
  if (growthPlanBeta.has_value() && growthPlanBeta.value() == beta) return;

  growthPlanBeta = beta;
  baseCouplingConstantsMemo.clear();
  closureGuideMemo.clear();
  lookaheadGuideMemo.clear();
  for (auto &[beadsAlreadyPlaced, plan] : growthPlanCache)
  {
    CBMC::prepareBaseCouplingConstants(beta, atoms.size(), plan, baseCouplingConstantsMemo);
    CBMC::prepareClosureGuides(beta, plan, closureGuideMemo);
    CBMC::prepareLookaheadGuides(beta, plan, lookaheadGuideMemo);
  }
}

void Component::setRecoilReferenceConformations(std::vector<std::vector<Atom>> conformations)
{
  recoilReferenceConformations = std::move(conformations);
  recoilReferenceStepEnergiesCache.clear();
}

const std::vector<double> &Component::recoilReferenceStepEnergies(
    const ForceField &forceField, const SimulationBox &simulationBox,
    const std::vector<std::size_t> &beadsAlreadyPlaced) const
{
  auto it = recoilReferenceStepEnergiesCache.find(beadsAlreadyPlaced);
  if (it != recoilReferenceStepEnergiesCache.end()) return it->second;

  const std::vector<CBMC::GrowStep> &plan = growthPlan(beadsAlreadyPlaced);
  std::vector<double> reference(plan.size());
  for (std::size_t seg = 0; seg != plan.size(); ++seg)
  {
    // The openness test sees only the external-stage share of the step's intramolecular non-bonded
    // pairs (the short-range ones are weighted in the torsion-spin selection), so the reference is
    // built from that same share.
    const Potentials::IntraMolecularPotentials &intra = plan[seg].nonBonded.external;
    double referenceEnergy = 0.0;
    if (recoilReferenceConformations.empty())
    {
      // No reference conformations built: fall back to the component's declared geometry.
      referenceEnergy =
          intra.computeInternalIntraVanDerWaalsAndCoulombEnergies(forceField, simulationBox, atoms).potentialEnergy();
    }
    else
    {
      // The MAXIMUM over the equilibrated conformations: any strain a valid chain exhibits at this
      // step is acceptable there (see the recoil-growth openness test for the rationale).
      for (const std::vector<Atom> &conformation : recoilReferenceConformations)
      {
        referenceEnergy = std::max(referenceEnergy,
                                   intra.computeInternalIntraVanDerWaalsAndCoulombEnergies(forceField, simulationBox,
                                                                                            conformation)
                                       .potentialEnergy());
      }
    }
    reference[seg] = std::max(0.0, referenceEnergy);
  }
  return recoilReferenceStepEnergiesCache.emplace(beadsAlreadyPlaced, std::move(reference)).first->second;
}

namespace
{
/// Whether a FIXED torsion runs through the bond (a, b) as its middle bond: a rotation about the bond changes it.
bool fixedTorsionThroughBond(const Potentials::IntraMolecularPotentials &potentials, std::size_t a, std::size_t b)
{
  for (const TorsionPotential &torsion : potentials.torsions)
  {
    if (torsion.type != TorsionType::Fixed) continue;
    const std::array<std::size_t, 4> &id = torsion.identifiers;
    if ((id[1] == a && id[2] == b) || (id[1] == b && id[2] == a)) return true;
  }
  return false;
}

/// Whether a FIXED improper torsion or a FIXED Urey-Bradley distance has an atom in a rigidly moved set and an atom
/// outside it that is not one of the 'axisAtoms': a zero-energy term that the rotation would change.
bool fixedImproperOrUreyBradleyCrossesSegment(const Potentials::IntraMolecularPotentials &potentials,
                                              const std::vector<bool> &inSegment,
                                              std::span<const std::size_t> axisAtoms)
{
  auto crosses = [&](std::span<const std::size_t> identifiers)
  {
    bool inside = false;
    bool outside = false;
    for (std::size_t atom : identifiers)
    {
      if (inSegment[atom])
        inside = true;
      else if (std::ranges::find(axisAtoms, atom) == axisAtoms.end())
        outside = true;
    }
    return inside && outside;
  };
  for (const TorsionPotential &improper : potentials.improperTorsions)
  {
    if (improper.type == TorsionType::Fixed && crosses(improper.identifiers)) return true;
  }
  for (const UreyBradleyPotential &ureyBradley : potentials.ureyBradleys)
  {
    if (ureyBradley.type == UreyBradleyType::Fixed && crosses(ureyBradley.identifiers)) return true;
  }
  return false;
}

/// Whether a FIXED or RIGID bend, or a FIXED torsion, has an atom in a rigidly moved set and an atom outside it
/// that is not one of the 'axisAtoms' (the atoms on the rotation axis keep their distances to both parts): such a
/// term changes under the rotation.
bool holonomicTermCrossesSegment(const Potentials::IntraMolecularPotentials &potentials,
                                 const std::vector<bool> &inSegment, std::span<const std::size_t> axisAtoms)
{
  auto crosses = [&](std::span<const std::size_t> identifiers)
  {
    bool inside = false;
    bool outside = false;
    for (std::size_t atom : identifiers)
    {
      if (inSegment[atom])
        inside = true;
      else if (std::ranges::find(axisAtoms, atom) == axisAtoms.end())
        outside = true;
    }
    return inside && outside;
  };
  for (const BendPotential &bend : potentials.bends)
  {
    if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
    if (crosses(bend.identifiers)) return true;
  }
  for (const TorsionPotential &torsion : potentials.torsions)
  {
    if (torsion.type != TorsionType::Fixed) continue;
    if (crosses(torsion.identifiers)) return true;
  }
  return fixedImproperOrUreyBradleyCrossesSegment(potentials, inSegment, axisAtoms);
}
}  // namespace

const std::vector<Component::PivotBond> &Component::pivotBonds() const
{
  if (pivotBondsCache.has_value()) return pivotBondsCache.value();

  std::vector<PivotBond> result;
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;

  // Collects the atoms reachable from 'root' without crossing the bond (root, excluded). The two
  // axis atoms are not part of the result (they lie on the rotation axis and do not move). Returns
  // nullopt when 'excluded' is reached through another path, i.e. the bond is part of a ring and
  // there is no well-defined part to rotate.
  auto partition = [&](std::size_t root, std::size_t excluded) -> std::optional<std::vector<std::size_t>>
  {
    std::vector<bool> visited(numberOfBeads, false);
    visited[root] = true;
    std::vector<std::size_t> stack{root};
    std::vector<std::size_t> collected;
    while (!stack.empty())
    {
      std::size_t current = stack.back();
      stack.pop_back();
      for (std::size_t neighbor : connectivityTable.findAllNeighbors(current))
      {
        if (neighbor == excluded)
        {
          if (current == root) continue;  // the pivot bond itself
          return std::nullopt;            // reached the other axis atom through a ring
        }
        if (!visited[neighbor])
        {
          visited[neighbor] = true;
          stack.push_back(neighbor);
          collected.push_back(neighbor);
        }
      }
    }
    return collected;
  };

  for (const std::array<std::size_t, 2> &bond : connectivityTable.findAllBonds())
  {
    // A bond between two atoms of the same rigid fragment cannot be a pivot axis: rotating about it
    // would change the internal geometry of the rigid body. Rigid fragments that lie entirely on
    // one side of a pivot bond are fine (they rotate rigidly, which preserves their geometry).
    const std::vector<std::size_t> &atomFragmentIds = fragmentGraph.atomFragmentIds;
    if (!atomFragmentIds.empty() && atomFragmentIds[bond[0]] == atomFragmentIds[bond[1]] &&
        fragmentGraph.fragments[atomFragmentIds[bond[0]]].isRigidBody())
    {
      continue;
    }

    // The rotation keeps every bond and bend (the other neighbours of an axis atom lie on its own side) and
    // changes only the torsions through the bond: a FIXED one is a holonomic constraint the move would break.
    if (fixedTorsionThroughBond(intraMolecularPotentials, bond[0], bond[1])) continue;

    std::optional<std::vector<std::size_t>> sideOfSecond = partition(bond[1], bond[0]);
    if (!sideOfSecond.has_value()) continue;  // ring bond

    // Rotate the smaller of the two parts; the choice is deterministic given the bond, so the
    // pivot-move proposal stays symmetric.
    std::size_t sizeOfFirstSide = numberOfBeads - 2 - sideOfSecond->size();
    std::vector<std::size_t> rotatedAtoms;
    if (sideOfSecond->size() <= sizeOfFirstSide)
    {
      rotatedAtoms = std::move(sideOfSecond.value());
    }
    else
    {
      rotatedAtoms = std::move(partition(bond[0], bond[1]).value());
    }
    if (rotatedAtoms.empty()) continue;  // terminal bond, nothing to rotate

    // FIXED improper torsions and FIXED Urey-Bradley distances that reach across the axis change as well
    std::vector<bool> rotated(numberOfBeads, false);
    for (std::size_t atom : rotatedAtoms) rotated[atom] = true;
    if (fixedImproperOrUreyBradleyCrossesSegment(intraMolecularPotentials, rotated, bond)) continue;

    result.push_back(PivotBond{bond, std::move(rotatedAtoms)});
  }

  pivotBondsCache = std::move(result);
  return pivotBondsCache.value();
}

const std::vector<Component::CrankshaftUnit> &Component::crankshaftUnits() const
{
  if (crankshaftUnitsCache.has_value()) return crankshaftUnitsCache.value();

  std::vector<CrankshaftUnit> result;
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;
  const std::vector<std::size_t> &atomFragmentIds = fragmentGraph.atomFragmentIds;

  // Enumerate all anchor pairs (a, b). Removing both anchors from the molecular graph splits it
  // into connected components; every component that is bonded to both anchors lies 'between' them
  // and is a candidate segment for rotation about the a-b axis. Since the anchors are fixed and
  // every path from the segment to the rest of the molecule passes through an anchor, a rigid
  // rotation of the segment preserves all bond lengths (distances to on-axis points are invariant).
  // This construction handles branched molecules (side chains attached to the segment are part of
  // its component and rotate along) and flexible rings (both arcs between two ring atoms are valid
  // segments), which the pivot move cannot sample.
  for (std::size_t anchorA = 0; anchorA + 1 < numberOfBeads; ++anchorA)
  {
    for (std::size_t anchorB = anchorA + 1; anchorB < numberOfBeads; ++anchorB)
    {
      std::vector<bool> visited(numberOfBeads, false);
      visited[anchorA] = true;
      visited[anchorB] = true;

      for (std::size_t seed = 0; seed < numberOfBeads; ++seed)
      {
        if (visited[seed]) continue;

        // Collect the connected component containing 'seed' in the graph without the anchors, and
        // record whether it is bonded to each anchor.
        std::vector<std::size_t> segment{seed};
        std::vector<std::size_t> stack{seed};
        visited[seed] = true;
        bool bondedToA = false;
        bool bondedToB = false;
        while (!stack.empty())
        {
          std::size_t current = stack.back();
          stack.pop_back();
          for (std::size_t neighbor : connectivityTable.findAllNeighbors(current))
          {
            if (neighbor == anchorA)
            {
              bondedToA = true;
            }
            else if (neighbor == anchorB)
            {
              bondedToB = true;
            }
            else if (!visited[neighbor])
            {
              visited[neighbor] = true;
              stack.push_back(neighbor);
              segment.push_back(neighbor);
            }
          }
        }

        if (!bondedToA || !bondedToB) continue;
        if (segment.size() > crankshaftMaxSegmentSize) continue;

        // Every rigid fragment must lie entirely inside or entirely outside the rotated segment;
        // a fragment straddling the boundary (including one containing an anchor) would deform.
        std::vector<bool> inSegment(numberOfBeads, false);
        for (std::size_t atom : segment) inSegment[atom] = true;
        bool deformsRigidFragment = false;
        for (std::size_t atom : segment)
        {
          if (atomFragmentIds.empty()) break;
          const auto &fragment = fragmentGraph.fragments[atomFragmentIds[atom]];
          if (!fragment.isRigidBody()) continue;
          for (std::size_t fragmentAtom : fragment.atoms)
          {
            if (!inSegment[fragmentAtom])
            {
              deformsRigidFragment = true;
              break;
            }
          }
          if (deformsRigidFragment) break;
        }
        if (deformsRigidFragment) continue;

        // The rotation keeps the geometry of the segment with the anchors, and of everything else; the bends at
        // the anchors between a segment atom and an outside atom, and the torsions across the anchors, change:
        // a FIXED or RIGID one is a holonomic constraint the move would break.
        const std::array<std::size_t, 2> anchors{anchorA, anchorB};
        if (holonomicTermCrossesSegment(intraMolecularPotentials, inSegment, anchors)) continue;

        std::sort(segment.begin(), segment.end());
        result.push_back(CrankshaftUnit{{anchorA, anchorB}, std::move(segment)});
      }
    }
  }

  crankshaftUnitsCache = std::move(result);
  return crankshaftUnitsCache.value();
}

namespace
{
// Whether 'atom' takes part in a holonomic (FIXED or RIGID) bond, bend or torsion that a move of
// the atom would change. With 'skipBonds' set, bonds are not counted (a rotation about an axis
// through the neighbours keeps every bond of the atom); with 'skipCentralBends' set, a bend whose
// central atom is 'atom' is not counted (a rotation about the axis through the two neighbours keeps
// that bend).
bool inHolonomicConstraint(const Potentials::IntraMolecularPotentials &potentials, std::size_t atom, bool skipBonds,
                           bool skipCentralBends)
{
  if (!skipBonds)
  {
    for (const BondPotential &bond : potentials.bonds)
    {
      if (bond.type != BondType::Fixed) continue;
      if (bond.identifiers[0] == atom || bond.identifiers[1] == atom) return true;
    }
  }
  for (const BendPotential &bend : potentials.bends)
  {
    if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
    if (bend.identifiers[0] == atom || bend.identifiers[2] == atom) return true;
    if (bend.identifiers[1] == atom && !skipCentralBends) return true;
  }
  for (const TorsionPotential &torsion : potentials.torsions)
  {
    if (torsion.type != TorsionType::Fixed) continue;
    if (std::find(torsion.identifiers.begin(), torsion.identifiers.end(), atom) != torsion.identifiers.end()) return true;
  }
  // FIXED improper torsions and FIXED Urey-Bradley (1-3) distances have no energy either: a move of one of their
  // atoms on its own changes them (the 1-3 partner of a Urey-Bradley term is never on a rotation axis through
  // the neighbours of the atom)
  for (const TorsionPotential &improper : potentials.improperTorsions)
  {
    if (improper.type != TorsionType::Fixed) continue;
    if (std::ranges::find(improper.identifiers, atom) != improper.identifiers.end()) return true;
  }
  for (const UreyBradleyPotential &ureyBradley : potentials.ureyBradleys)
  {
    if (ureyBradley.type != UreyBradleyType::Fixed) continue;
    if (ureyBradley.identifiers[0] == atom || ureyBradley.identifiers[1] == atom) return true;
  }
  return false;
}
}  // namespace

const std::vector<std::size_t> &Component::displaceableBeads() const
{
  if (displaceableBeadsCache.has_value()) return displaceableBeadsCache.value();

  std::vector<std::size_t> result;
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;
  for (std::size_t atom = 0; atom < numberOfBeads; ++atom)
  {
    // A bead inside a rigid fragment of more than one atom cannot move on its own.
    if (!fragmentGraph.atomFragmentIds.empty())
    {
      const auto &fragment = fragmentGraph.fragments[fragmentGraph.atomFragmentIds[atom]];
      if (fragment.isRigidBody() && fragment.atoms.size() > 1) continue;
    }
    // A displacement changes every bond, bend and torsion the bead takes part in.
    if (inHolonomicConstraint(intraMolecularPotentials, atom, false, false)) continue;
    result.push_back(atom);
  }

  displaceableBeadsCache = std::move(result);
  return displaceableBeadsCache.value();
}

const std::vector<Component::FlipBead> &Component::flipBeads() const
{
  if (flipBeadsCache.has_value()) return flipBeadsCache.value();

  std::vector<FlipBead> result;
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;
  for (std::size_t atom = 0; atom < numberOfBeads; ++atom)
  {
    std::vector<std::size_t> neighbours = connectivityTable.findAllNeighbors(atom);
    // Only beads with one or two neighbours have a bond-length-preserving rotation.
    if (neighbours.empty() || neighbours.size() > 2) continue;
    if (!fragmentGraph.atomFragmentIds.empty())
    {
      const auto &fragment = fragmentGraph.fragments[fragmentGraph.atomFragmentIds[atom]];
      if (fragment.isRigidBody() && fragment.atoms.size() > 1) continue;
    }
    // The rotation keeps the bonds of the bead and, for two neighbours, the bend centred on it;
    // every other bend and every torsion containing the bead changes.
    if (inHolonomicConstraint(intraMolecularPotentials, atom, true, neighbours.size() == 2)) continue;
    std::sort(neighbours.begin(), neighbours.end());
    result.push_back(FlipBead{atom, std::move(neighbours)});
  }

  flipBeadsCache = std::move(result);
  return flipBeadsCache.value();
}

const std::vector<Component::ConcertedRotationWindow> &Component::concertedRotationWindows() const
{
  if (concertedRotationWindowsCache.has_value()) return concertedRotationWindowsCache.value();

  std::vector<ConcertedRotationWindow> result;
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;
  const std::vector<std::size_t> &atomFragmentIds = fragmentGraph.atomFragmentIds;

  // Bends that the move cannot change: FIXED and RIGID types are holonomic constraints. The move
  // preserves every bend along the backbone and every bend inside a rigidly carried side group, but
  // a bend at a1 between a2 and a side group of a1 (or at a6 between a5 and a side group of a6)
  // changes, since only a2 (a5) moves.
  auto holonomicBend = [&](std::size_t center, std::size_t moving, std::size_t keptNeighbor)
  {
    for (const BendPotential &bend : intraMolecularPotentials.bends)
    {
      if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
      if (bend.identifiers[1] != center) continue;
      const std::size_t x = bend.identifiers[0], y = bend.identifiers[2];
      const std::size_t other = (x == moving) ? y : (y == moving ? x : center);
      if (other != center && other != keptNeighbor) return true;
    }
    return false;
  };

  // Every simple backbone path a1 ... a7 (both directions are distinct windows: the driver sits at
  // the a0-a1 end), extended by a0 (any neighbour of a1 off the path) and a8 (the lowest-index
  // neighbour of a7 off the path, if any).
  std::array<std::size_t, 7> path{};
  std::vector<bool> onPath(numberOfBeads, false);

  auto tryWindow = [&](std::size_t a0, std::optional<std::size_t> a8)
  {
    ConcertedRotationWindow window{};
    window.backbone[0] = a0;
    for (std::size_t i = 0; i != 7; ++i) window.backbone[i + 1] = path[i];
    window.a8 = a8;
    const std::array<std::size_t, 8> &b = window.backbone;

    // group[atom]: 0 = fixed, i = moves rigidly with backbone atom b[i] (i = 2 .. 5), unassigned = max.
    constexpr std::size_t unassigned = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> group(numberOfBeads, unassigned);
    for (std::size_t atom : b) group[atom] = 0;
    if (a8.has_value()) group[a8.value()] = 0;
    for (std::size_t i = 2; i <= 5; ++i) group[b[i]] = i;

    // Side groups of a2 ... a5: everything reachable from a non-backbone neighbour without passing
    // through another window atom. Reaching a second window atom means a ring through the window
    // (the side group would have to deform), reaching a side group of another backbone atom the same.
    for (std::size_t i = 2; i <= 5; ++i)
    {
      std::vector<std::size_t> stack{};
      for (std::size_t neighbor : connectivityTable.findAllNeighbors(b[i]))
      {
        if (neighbor == b[i - 1] || neighbor == b[i + 1]) continue;  // the backbone bonds
        if (group[neighbor] == unassigned)
        {
          group[neighbor] = i;
          stack.push_back(neighbor);
          window.substituents[i - 2].push_back(neighbor);
        }
        else if (group[neighbor] != i)
        {
          // A bond to another window atom or to the side group of another backbone atom: a ring
          // through the window, which the move would deform.
          return;
        }
      }
      while (!stack.empty())
      {
        const std::size_t current = stack.back();
        stack.pop_back();
        for (std::size_t neighbor : connectivityTable.findAllNeighbors(current))
        {
          if (group[neighbor] == unassigned)
          {
            group[neighbor] = i;
            stack.push_back(neighbor);
            window.substituents[i - 2].push_back(neighbor);
          }
          else if (group[neighbor] != i)
          {
            return;  // the side group closes onto a fixed atom or another moving group
          }
        }
      }
    }

    // Rigid fragments must lie entirely in one group (fixed, or one rigidly carried backbone atom
    // with its side group); a fragment spanning two groups would deform.
    if (!atomFragmentIds.empty())
    {
      for (const auto &fragment : fragmentGraph.fragments)
      {
        if (!fragment.isRigidBody() || fragment.atoms.empty()) continue;
        std::size_t fragmentGroup = group[fragment.atoms.front()];
        if (fragmentGroup == unassigned) fragmentGroup = 0;
        for (std::size_t atom : fragment.atoms)
        {
          const std::size_t atomGroup = group[atom] == unassigned ? 0 : group[atom];
          if (atomGroup != fragmentGroup) return;
        }
      }
    }

    // Holonomic bends at the window ends that the move would violate.
    if (holonomicBend(b[1], b[2], b[0]) || holonomicBend(b[6], b[5], b[7])) return;

    // FIXED torsions: every torsion of the backbone and across a moving group changes; a torsion is kept only
    // when its four atoms move as one group (fixed, or one backbone atom with its side group).
    for (const TorsionPotential &torsion : intraMolecularPotentials.torsions)
    {
      if (torsion.type != TorsionType::Fixed) continue;
      auto groupOf = [&](std::size_t atom) { return group[atom] == unassigned ? 0 : group[atom]; };
      const std::size_t first = groupOf(torsion.identifiers[0]);
      for (std::size_t atom : torsion.identifiers)
      {
        if (groupOf(atom) != first) return;
      }
    }
    // FIXED improper torsions likewise; a FIXED Urey-Bradley distance is kept inside one group and between two
    // window atoms (the closure keeps the bonds and the bends of the backbone, and so its 1-3 distances)
    for (const TorsionPotential &improper : intraMolecularPotentials.improperTorsions)
    {
      if (improper.type != TorsionType::Fixed) continue;
      auto groupOf = [&](std::size_t atom) { return group[atom] == unassigned ? 0 : group[atom]; };
      const std::size_t first = groupOf(improper.identifiers[0]);
      for (std::size_t atom : improper.identifiers)
      {
        if (groupOf(atom) != first) return;
      }
    }
    for (const UreyBradleyPotential &ureyBradley : intraMolecularPotentials.ureyBradleys)
    {
      if (ureyBradley.type != UreyBradleyType::Fixed) continue;
      auto groupOf = [&](std::size_t atom) { return group[atom] == unassigned ? 0 : group[atom]; };
      const std::size_t x = ureyBradley.identifiers[0], y = ureyBradley.identifiers[1];
      if (groupOf(x) == groupOf(y)) continue;
      // (two window atoms two apart along the backbone, the ends of one of its bends: any two window atoms were
      // let through, and the distance between the first and the fifth is one the move changes)
      const auto px = std::ranges::find(b, x);
      const auto py = std::ranges::find(b, y);
      if (px == b.end() || py == b.end()) return;
      if (std::abs(px - py) != 2) return;
    }

    for (std::vector<std::size_t> &substituent : window.substituents)
    {
      std::sort(substituent.begin(), substituent.end());
    }
    result.push_back(std::move(window));
  };

  auto extend = [&](auto &self, std::size_t depth) -> void
  {
    if (depth == 7)
    {
      const std::size_t a1 = path[0], a7 = path[6];
      std::optional<std::size_t> a8{};
      for (std::size_t neighbor : connectivityTable.findAllNeighbors(a7))
      {
        if (!onPath[neighbor] && (!a8.has_value() || neighbor < a8.value())) a8 = neighbor;
      }
      for (std::size_t a0 : connectivityTable.findAllNeighbors(a1))
      {
        if (onPath[a0]) continue;
        tryWindow(a0, a8);
      }
      return;
    }
    for (std::size_t neighbor : connectivityTable.findAllNeighbors(path[depth - 1]))
    {
      if (onPath[neighbor]) continue;
      onPath[neighbor] = true;
      path[depth] = neighbor;
      self(self, depth + 1);
      onPath[neighbor] = false;
    }
  };

  for (std::size_t a1 = 0; a1 < numberOfBeads; ++a1)
  {
    std::fill(onPath.begin(), onPath.end(), false);
    onPath[a1] = true;
    path[0] = a1;
    extend(extend, 1);
  }

  concertedRotationWindowsCache = std::move(result);
  return concertedRotationWindowsCache.value();
}

const Component::BridgingTopology &Component::bridgingTopology() const
{
  if (bridgingTopologyCache.has_value()) return bridgingTopologyCache.value();

  BridgingTopology result{};
  const std::size_t numberOfBeads = connectivityTable.numberOfBeads;
  constexpr std::size_t unassigned = std::numeric_limits<std::size_t>::max();

  auto finish = [&]() -> const BridgingTopology &
  {
    bridgingTopologyCache = std::move(result);
    return bridgingTopologyCache.value();
  };

  // The moves relabel whole chain parts, which needs an unambiguous backbone with side groups that
  // hang off a single backbone atom each: the bond graph must be a tree. A connected graph is a tree
  // when it has one bond less than atoms; connectivity is verified below (every atom gets a unit).
  if (numberOfBeads < 7 || !endToEndAtoms.has_value()) return finish();
  if (connectivityTable.findAllBonds().size() + 1 != numberOfBeads) return finish();

  const std::vector<std::size_t> backbone = backboneAtoms();
  if (backbone.size() < 7) return finish();
  const std::size_t numberOfUnits = backbone.size();

  // Units: each backbone atom with everything reachable from it without passing through another
  // backbone atom, in breadth-first order (neighbours in ascending index order) so that congruent
  // side groups list their atoms in the same order.
  std::vector<std::size_t> unitOfAtom(numberOfBeads, unassigned);
  for (std::size_t k = 0; k != numberOfUnits; ++k) unitOfAtom[backbone[k]] = k;
  result.units.resize(numberOfUnits);
  for (std::size_t k = 0; k != numberOfUnits; ++k)
  {
    BridgingTopology::Unit &unit = result.units[k];
    unit.backboneAtom = backbone[k];
    std::deque<std::size_t> queue{backbone[k]};
    while (!queue.empty())
    {
      const std::size_t current = queue.front();
      queue.pop_front();
      for (std::size_t neighbor : connectivityTable.findAllNeighbors(current))
      {
        if (unitOfAtom[neighbor] != unassigned) continue;
        unitOfAtom[neighbor] = k;
        unit.sideAtoms.push_back(neighbor);
        queue.push_back(neighbor);
      }
    }
  }
  if (std::ranges::any_of(unitOfAtom, [](std::size_t unit) { return unit == unassigned; })) return finish();
  result.unitOfAtom = unitOfAtom;

  auto backboneAtom = [&](std::size_t unit) { return result.units[unit].backboneAtom; };

  // FIXED and RIGID bends are holonomic constraints. A closure preserves every backbone bend and the
  // bends inside a rigidly carried trimer unit, but a bend at the anchor a2 between the new a3 and a
  // side group of a2 (or at a6 between a5 and a side group of a6) changes.
  auto holonomicBend = [&](std::size_t center, std::size_t moving, std::size_t keptNeighbor)
  {
    for (const BendPotential &bend : intraMolecularPotentials.bends)
    {
      if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
      if (bend.identifiers[1] != center) continue;
      const std::size_t x = bend.identifiers[0], y = bend.identifiers[2];
      const std::size_t other = (x == moving) ? y : (y == moving ? x : center);
      if (other != center && other != keptNeighbor) return true;
    }
    return false;
  };

  // A site is valid when the anchors exist, when no rigid fragment would deform (a fragment must lie
  // inside the head, inside one trimer unit, or inside the tail: the trimer units move rigidly and
  // independently, and head and tail are relabelled to different chain parts), and when no
  // holonomic bend at the anchors is violated.
  auto siteIsValid = [&](std::size_t s) -> bool
  {
    if (s < 1 || s + 5 >= numberOfUnits) return false;
    auto group = [&](std::size_t atom) -> std::size_t
    {
      const std::size_t k = unitOfAtom[atom];
      if (k <= s) return 0;
      if (k >= s + 4) return 4;
      return k - s;
    };
    for (const auto &fragment : fragmentGraph.fragments)
    {
      if (!fragment.isRigidBody() || fragment.atoms.empty()) continue;
      const std::size_t fragmentGroup = group(fragment.atoms.front());
      for (std::size_t atom : fragment.atoms)
      {
        if (group(atom) != fragmentGroup) return false;
      }
    }
    if (holonomicBend(backboneAtom(s), backboneAtom(s + 1), backboneAtom(s - 1))) return false;
    if (holonomicBend(backboneAtom(s + 4), backboneAtom(s + 3), backboneAtom(s + 5))) return false;
    // FIXED torsions: kept only when the four atoms stay in one part (head, one trimer unit, or tail)
    for (const TorsionPotential &torsion : intraMolecularPotentials.torsions)
    {
      if (torsion.type != TorsionType::Fixed) continue;
      const std::size_t first = group(torsion.identifiers[0]);
      for (std::size_t atom : torsion.identifiers)
      {
        if (group(atom) != first) return false;
      }
    }
    // FIXED improper torsions likewise; a FIXED Urey-Bradley distance is kept inside one part and between two
    // backbone atoms (the closure keeps the bonds and the bends of the backbone, and so its 1-3 distances)
    for (const TorsionPotential &improper : intraMolecularPotentials.improperTorsions)
    {
      if (improper.type != TorsionType::Fixed) continue;
      const std::size_t first = group(improper.identifiers[0]);
      for (std::size_t atom : improper.identifiers)
      {
        if (group(atom) != first) return false;
      }
    }
    for (const UreyBradleyPotential &ureyBradley : intraMolecularPotentials.ureyBradleys)
    {
      if (ureyBradley.type != UreyBradleyType::Fixed) continue;
      const std::size_t x = ureyBradley.identifiers[0], y = ureyBradley.identifiers[1];
      if (group(x) == group(y)) continue;
      if (x != backboneAtom(unitOfAtom[x]) || y != backboneAtom(unitOfAtom[y])) return false;
      // Kept only where it is the distance over one backbone bend whose two bonds are held as well. Any two
      // backbone atoms were let through, whatever lay between them. And a rebridging closes onto the atoms of
      // another chain (or of the reversed segment) at the bond lengths it finds there: with harmonic bonds the
      // arms of the bend at a junction change length, and the distance across it with them.
      const std::size_t ux = unitOfAtom[x], uy = unitOfAtom[y];
      if ((ux > uy ? ux - uy : uy - ux) != 2) return false;
      const std::size_t middle = backboneAtom((ux + uy) / 2);
      const auto heldBond = [&](std::size_t u, std::size_t v)
      {
        return std::ranges::any_of(intraMolecularPotentials.bonds, [&](const BondPotential &bond)
        {
          return bond.type == BondType::Fixed &&
                 ((bond.identifiers[0] == u && bond.identifiers[1] == v) ||
                  (bond.identifiers[0] == v && bond.identifiers[1] == u));
        });
      };
      if (!heldBond(x, middle) || !heldBond(middle, y)) return false;
    }
    return true;
  };
  for (std::size_t s = 0; s != numberOfUnits; ++s)
  {
    if (siteIsValid(s)) result.sites.push_back(s);
  }

  // Two units are congruent when their atoms (backbone atom first, then the side atoms in
  // breadth-first order) agree in pseudo-atom type and charge, and are bonded identically. The
  // intramolecular double rebridging copies the positions of one unit into the slots of the other.
  auto unitAtoms = [&](std::size_t k)
  {
    std::vector<std::size_t> atoms{backboneAtom(k)};
    atoms.insert(atoms.end(), result.units[k].sideAtoms.begin(), result.units[k].sideAtoms.end());
    return atoms;
  };
  auto unitsCongruent = [&](std::size_t k, std::size_t l) -> bool
  {
    const std::vector<std::size_t> atomsK = unitAtoms(k), atomsL = unitAtoms(l);
    if (atomsK.size() != atomsL.size()) return false;
    for (std::size_t p = 0; p != atomsK.size(); ++p)
    {
      const Atom &atomK = definedAtoms[atomsK[p]].first;
      const Atom &atomL = definedAtoms[atomsL[p]].first;
      if (atomK.type != atomL.type || atomK.charge != atomL.charge) return false;
      for (std::size_t q = p + 1; q != atomsK.size(); ++q)
      {
        if (connectivityTable[atomsK[p], atomsK[q]] != connectivityTable[atomsL[p], atomsL[q]]) return false;
      }
    }
    return true;
  };
  // The rigid fragments of the reversed segment a+4 ... b: slot k takes the positions of unit a+4+b-k, atom by
  // atom, and nothing in the energy holds a rigid fragment to its reference geometry. A fragment of the segment
  // must lie inside one unit (the units are placed one by one), map onto a rigid fragment of the mirrored unit,
  // and have the pairwise distances of that fragment: the relabelled body must fit the slot's rigid reference
  // geometry exactly, as for the repeat units of the reptation. (A site only tells that a fragment is not cut by
  // its trimer: every fragment inside the segment is in the tail of 'a' and in the head of 'b'.)
  auto rigidFragmentsCongruent = [&](std::size_t a, std::size_t b) -> bool
  {
    for (std::size_t k = a + 4; k <= b; ++k)
    {
      const std::vector<std::size_t> atomsK = unitAtoms(k), atomsS = unitAtoms(a + 4 + b - k);
      auto image = [&](std::size_t atom) -> std::optional<std::size_t>
      {
        const auto found = std::ranges::find(atomsK, atom);
        if (found == atomsK.end()) return std::nullopt;
        return atomsS[static_cast<std::size_t>(found - atomsK.begin())];
      };
      for (std::size_t atom : atomsK)
      {
        const auto &fragment = fragmentGraph.fragments[fragmentGraph.atomFragmentIds[atom]];
        if (!fragment.isRigidBody()) continue;
        std::vector<std::size_t> mapped{};
        for (std::size_t fragmentAtom : fragment.atoms)
        {
          const std::optional<std::size_t> mappedAtom = image(fragmentAtom);
          if (!mappedAtom.has_value()) return false;
          mapped.push_back(mappedAtom.value());
        }
        const auto &mappedFragment = fragmentGraph.fragments[fragmentGraph.atomFragmentIds[mapped.front()]];
        if (!mappedFragment.isRigidBody() ||
            std::set<std::size_t>(mappedFragment.atoms.begin(), mappedFragment.atoms.end()) !=
                std::set<std::size_t>(mapped.begin(), mapped.end()))
        {
          return false;
        }
        for (std::size_t p = 0; p != mapped.size(); ++p)
        {
          for (std::size_t q = p + 1; q != mapped.size(); ++q)
          {
            const double distance =
                (definedAtoms[fragment.atoms[p]].first.position - definedAtoms[fragment.atoms[q]].first.position)
                    .length();
            const double mappedDistance =
                (definedAtoms[mapped[p]].first.position - definedAtoms[mapped[q]].first.position).length();
            if (std::abs(distance - mappedDistance) > 1e-6) return false;
          }
        }
      }
    }
    return true;
  };
  // The side groups of the reversed segment: slot k takes the atoms of unit s = a+4+b-k with the chain running
  // through it in the opposite direction. Carrying the side atoms rigidly from the local frame (s; s-1, s+1) to
  // the frame (k; k-1, k+1) keeps the handedness of the unit with respect to the chain direction, copying them
  // in place inverts it (the two in-plane frame vectors are interchanged). Which map takes the declared stereo
  // pattern onto itself follows from the declared chiral centres: for a centre C whose atoms lie in slot k
  // (its backbone atom, its side atoms, the two neighbouring backbone atoms), the re-projection gives it the
  // handedness that its image phi(C) in unit s has in every valid configuration, which is known when phi(C) is
  // (a permutation of) a declared centre; the in-place copy gives the opposite. A centre whose image is not
  // declared decides nothing (the move checks the centres of every trial configuration anyway). A pair on which
  // the centres disagree can never keep the pattern and is dropped.
  auto declaredSign = [](const ChiralCenter &center)
  { return center.type == ChiralCenter::Chirality::R_Chiral ? 1.0 : -1.0; };
  auto sideGroupReprojection = [&](std::size_t a, std::size_t b, bool& decided) -> std::optional<bool>
  {
    std::optional<bool> decision{};
    for (const ChiralCenter &center : intraMolecularPotentials.chiralCenters)
    {
      const std::size_t k = unitOfAtom[center.ids[0]];
      if (k < a + 4 || k > b) continue;
      const std::size_t s = a + 4 + b - k;
      auto image = [&](std::size_t atom) -> std::optional<std::size_t>
      {
        if (atom == backboneAtom(k)) return backboneAtom(s);
        if (atom == backboneAtom(k - 1)) return backboneAtom(s - 1);
        if (atom == backboneAtom(k + 1)) return backboneAtom(s + 1);
        const std::vector<std::size_t> &sideAtoms = result.units[k].sideAtoms;
        const auto found = std::ranges::find(sideAtoms, atom);
        if (found == sideAtoms.end()) return std::nullopt;
        return result.units[s].sideAtoms[static_cast<std::size_t>(found - sideAtoms.begin())];
      };
      std::array<std::size_t, 4> mapped{};
      bool inSlot = true;
      for (std::size_t i = 0; i != 4 && inSlot; ++i)
      {
        const std::optional<std::size_t> atom = image(center.ids[i]);
        inSlot = atom.has_value();
        if (inSlot) mapped[i] = atom.value();
      }
      if (!inSlot) continue;

      // the handedness of the image: the declared centre on the same four atoms, times the parity of the
      // permutation between the two orderings (the signed volume is antisymmetric in its four atoms)
      std::optional<double> imageSign{};
      for (const ChiralCenter &declared : intraMolecularPotentials.chiralCenters)
      {
        std::array<std::size_t, 4> sortedMapped = mapped, sortedDeclared = declared.ids;
        std::ranges::sort(sortedMapped);
        std::ranges::sort(sortedDeclared);
        if (sortedMapped != sortedDeclared) continue;
        std::array<std::size_t, 4> permutation{};
        for (std::size_t i = 0; i != 4; ++i)
        {
          permutation[i] = static_cast<std::size_t>(std::ranges::find(mapped, declared.ids[i]) - mapped.begin());
        }
        std::size_t inversions = 0;
        for (std::size_t i = 0; i != 4; ++i)
          for (std::size_t j = i + 1; j != 4; ++j)
            if (permutation[i] > permutation[j]) ++inversions;
        imageSign = declaredSign(declared) * (inversions % 2 == 0 ? 1.0 : -1.0);
        break;
      }
      if (!imageSign.has_value()) continue;

      // A centre without either neighbouring backbone atom (a centre of the side group itself) is carried as a
      // whole by both maps, which are proper rigid motions of the backbone atom and its side atoms: it keeps the
      // handedness of its image whichever map is taken. It decides nothing between the two, and a pair whose image
      // has the other handedness can not keep the pattern at all. Taken by the rule of the backbone centres below,
      // it asked for the re-projection where both maps do (and dropped the pair when a backbone centre asked for
      // the copy in place), and for the copy in place where neither does (a pair that no trial could pass).
      const bool hasNeighbour = std::ranges::any_of(
          center.ids, [&](std::size_t atom) { return atom == backboneAtom(k - 1) || atom == backboneAtom(k + 1); });
      if (!hasNeighbour)
      {
        if (imageSign.value() != declaredSign(center)) return std::nullopt;
        continue;
      }

      const bool reproject = (imageSign.value() == declaredSign(center));
      if (decision.has_value() && decision.value() != reproject) return std::nullopt;
      decision = reproject;
    }
    decided = decision.has_value();
    return decision.value_or(true);
  };

  // A re-projected side group takes the angles of its source to the neighbour the local frame is built on (slot
  // k - 1) and, where the backbone bend at the slot is that at the source, to the other neighbour (slot k + 1) too.
  // The side group of the boundary slot a + 4 comes from unit b: its angle to a + 5 becomes, at best, what its
  // source's was to b + 1. That is an atom of the trimer of 'b', to which no side atom of b has a holonomic bend (the
  // site is refused then), and the angle fluctuates. So a FIXED or RIGID bend from a side atom of a + 4 to a + 5 is
  // broken by the re-projection whatever the backbone bends are: with FIXED backbone bends of one value at a + 4 and
  // at b it was taken to hold, where the two units differ in the bends of their side atoms. Such a pair copies its
  // side groups in place when no declared centre asks for the re-projection, and is dropped otherwise.
  auto holonomicBendBetween = [&](std::size_t x, std::size_t center, std::size_t y) -> const BendPotential*
  {
    for (const BendPotential& bend : intraMolecularPotentials.bends)
    {
      if (bend.type != BendType::Fixed && bend.type != BendType::Rigid) continue;
      if (bend.identifiers[1] != center) continue;
      if ((bend.identifiers[0] == x && bend.identifiers[2] == y) ||
          (bend.identifiers[0] == y && bend.identifiers[2] == x))
      {
        return &bend;
      }
    }
    return nullptr;
  };
  auto reprojectionBreaksBendAtNearSlot = [&](std::size_t a)
  {
    const std::size_t k = a + 4;
    return std::ranges::any_of(result.units[k].sideAtoms, [&](std::size_t side)
                               { return holonomicBendBetween(side, backboneAtom(k), backboneAtom(k + 1)) != nullptr; });
  };
  // The other boundary slot, b, whose side group comes from unit a + 4. Its frame is built on b - 1, and the
  // frame of the source on a + 3: so the side group's angle to b - 1 becomes what its source's was to a + 3, an
  // atom of the trimer of 'a' that is under no constraint to it (a holonomic bend there refuses the site). In a
  // chain whose units carry the same bends the bend from a side atom of b to b - 1 is then not holonomic either;
  // where the two units differ in that, it is, and the re-projection would break it.
  auto reprojectionBreaksBendAtFarSlot = [&](std::size_t b)
  {
    return std::ranges::any_of(result.units[b].sideAtoms, [&](std::size_t side)
                               { return holonomicBendBetween(side, backboneAtom(b), backboneAtom(b - 1)) != nullptr; });
  };

  // The holonomic terms of the reversed segment. Unit congruence compares atoms and bonds, not the terms: slot k
  // takes the positions of unit s = a+4+b-k, and a FIXED bond, a FIXED or RIGID bend, a FIXED torsion or improper
  // torsion or a FIXED Urey-Bradley distance of the slot (none of which has an energy) then has the value its
  // image had. Copied in place the whole segment moves as the mirror image phi of itself (atom p of slot k onto
  // atom p of unit s), so that a term on atoms inside the segment holds when the same constraint, with the same
  // value, is declared on the images. Re-projected, the units move rigidly and the backbone as in place: the terms
  // inside one unit and along the backbone hold on the same condition, a bend from a side atom to the backbone
  // neighbour k - 1 or k + 1 takes the value of its source to s - 1 or s + 1 (the frames are built on those), and
  // nothing is known of a term that reaches further across units. The terms that reach out of the segment are the
  // matter of the sites and of the two boundary tests above.
  auto holonomicTermsHeld = [&](std::size_t a, std::size_t b, bool reproject) -> bool
  {
    std::vector<std::size_t> phi(numberOfBeads, unassigned);
    for (std::size_t k = a + 4; k <= b; ++k)
    {
      const std::vector<std::size_t> atomsK = unitAtoms(k), atomsS = unitAtoms(a + 4 + b - k);
      for (std::size_t p = 0; p != atomsK.size(); ++p) phi[atomsK[p]] = atomsS[p];
    }
    auto inSegment = [&](std::span<const std::size_t> ids)
    { return std::ranges::all_of(ids, [&](std::size_t atom) { return phi[atom] != unassigned; }); };
    auto isBackbone = [&](std::size_t atom) { return atom == backboneAtom(unitOfAtom[atom]); };
    auto oneUnit = [&](std::span<const std::size_t> ids)
    { return std::ranges::all_of(ids, [&](std::size_t atom) { return unitOfAtom[atom] == unitOfAtom[ids[0]]; }); };
    auto allBackbone = [&](std::span<const std::size_t> ids) { return std::ranges::all_of(ids, isBackbone); };
    // the same constraint on the image atoms (in either order), with the same value
    auto declared = [&](const auto &terms, const auto &term, std::span<const std::size_t> image) -> bool
    {
      return std::ranges::any_of(terms, [&](const auto &other)
      {
        if (other.type != term.type || other.parameters[0] != term.parameters[0]) return false;
        return std::ranges::equal(other.identifiers, image) ||
               std::equal(other.identifiers.begin(), other.identifiers.end(), image.rbegin(), image.rend());
      });
    };
    // 0: no concern, 1: held, 2: not held
    auto check = [&](const auto &terms, const auto &term) -> bool
    {
      const std::span<const std::size_t> ids(term.identifiers);
      if (!inSegment(ids)) return true;
      std::vector<std::size_t> image(ids.size());
      for (std::size_t i = 0; i != ids.size(); ++i) image[i] = phi[ids[i]];
      if (!reproject || oneUnit(ids) || allBackbone(ids)) return declared(terms, term, image);
      // re-projected, from a side atom of slot k to a neighbouring backbone atom: three atoms (side, k, k +- 1)
      if (ids.size() == 3 && isBackbone(ids[1]))
      {
        const std::size_t k = unitOfAtom[ids[1]];
        const std::size_t s = a + 4 + b - k;
        for (std::size_t end : {0uz, 2uz})
        {
          const std::size_t neighbour = ids[end], side = ids[2 - end];
          if (!isBackbone(neighbour) || unitOfAtom[side] != k) continue;
          const std::size_t unit = unitOfAtom[neighbour];
          // the image of the neighbour k - 1 is s - 1 and of k + 1 is s + 1; outside the segment at its two
          // ends, which the boundary tests above have decided
          const std::size_t source = unit + 1 == k ? s - 1 : s + 1;
          if (source < a + 4 || source > b) return true;
          return declared(terms, term, std::array{phi[side], backboneAtom(s), backboneAtom(source)});
        }
      }
      return false;
    };
    const auto &potentials = intraMolecularPotentials;
    for (const BondPotential &bond : potentials.bonds)
      if (bond.type == BondType::Fixed && !check(potentials.bonds, bond)) return false;
    for (const BendPotential &bend : potentials.bends)
      if ((bend.type == BendType::Fixed || bend.type == BendType::Rigid) && !check(potentials.bends, bend))
        return false;
    for (const TorsionPotential &torsion : potentials.torsions)
      if (torsion.type == TorsionType::Fixed && !check(potentials.torsions, torsion)) return false;
    for (const TorsionPotential &improper : potentials.improperTorsions)
      if (improper.type == TorsionType::Fixed && !check(potentials.improperTorsions, improper)) return false;
    for (const UreyBradleyPotential &ureyBradley : potentials.ureyBradleys)
      if (ureyBradley.type == UreyBradleyType::Fixed && !check(potentials.ureyBradleys, ureyBradley)) return false;
    return true;
  };

  for (std::size_t a : result.sites)
  {
    for (std::size_t b : result.sites)
    {
      if (b < a + 5) continue;
      bool congruent = true;
      for (std::size_t k = a + 4; congruent && k <= b; ++k)
      {
        congruent = unitsCongruent(k, a + 4 + b - k);
      }
      if (!congruent) continue;
      if (!rigidFragmentsCongruent(a, b)) continue;
      bool decided = false;
      const std::optional<bool> decision = sideGroupReprojection(a, b, decided);
      if (!decision.has_value()) continue;
      bool reproject = decision.value();
      if (reproject && (reprojectionBreaksBendAtNearSlot(a) || reprojectionBreaksBendAtFarSlot(b)))
      {
        if (decided) continue;
        reproject = false;
      }
      if (!holonomicTermsHeld(a, b, reproject)) continue;
      result.sitePairs.push_back({a, b});
      result.sitePairReprojectsSideGroups.push_back(reproject);
    }
  }

  // The reach of a trimer: the sum of its four backbone bond lengths (the fixed or equilibrium
  // length of the bond potential when it has one, otherwise the reference geometry). Bond lengths
  // are preserved by the closure, so no bridge can span more than the sum of the actual lengths.
  auto bondLength = [&](std::size_t A, std::size_t B) -> double
  {
    double length = (definedAtoms[A].first.position - definedAtoms[B].first.position).length();
    if (const std::optional<BondPotential> bond = intraMolecularPotentials.findBondPotential(A, B))
    {
      if (bond->type == BondType::Fixed) length = std::max(length, bond->parameters[0]);
      if (bond->type == BondType::Harmonic) length = std::max(length, bond->parameters[1]);
    }
    return length;
  };
  double maximumBridgeDistance = 0.0;
  for (std::size_t s : result.sites)
  {
    double reach = 0.0;
    for (std::size_t k = s; k != s + 4; ++k) reach += bondLength(backboneAtom(k), backboneAtom(k + 1));
    maximumBridgeDistance = std::max(maximumBridgeDistance, reach);
  }
  result.maximumBridgeDistance = maximumBridgeDistance;

  return finish();
}

bool Component::isInsideRigidFragment(std::span<const std::size_t> ids) const
{
  return fragmentGraph.isInsideRigidFragment(ids);
}

std::optional<std::size_t> Component::rigidFragmentContaining(std::size_t bead) const
{
  if (fragmentGraph.atomFragmentIds.empty() || bead >= fragmentGraph.atomFragmentIds.size())
  {
    return std::nullopt;
  }
  std::size_t f = fragmentGraph.atomFragmentIds[bead];
  if (f < fragmentGraph.fragments.size() && fragmentGraph.fragments[f].isRigidBody())
  {
    return f;
  }
  return std::nullopt;
}

void Component::updateLnPartitionFunction(double temperature)
{
  if (!lnPartitionFunctionSpecies.has_value()) return;
  lnPartitionFunction = PartitionFunction::logPartitionFunction(
      lnPartitionFunctionSpecies.value(), temperature,
      lnPartitionFunctionFromJANAF ? PartitionFunction::Source::JANAF : PartitionFunction::Source::NASA);
}

bool Component::isSemiFlexible() const { return fragmentGraph.isSemiFlexible(); }

std::size_t Component::numberOfRigidFragments() const { return fragmentGraph.numberOfRigidFragments(); }

void Component::regenerateFragmentAtoms(const GroupState &state, std::size_t fragmentIndex,
                                        std::span<Atom> moleculeAtoms) const
{
  fragmentGraph.fragments[fragmentIndex].regenerateAtoms(state, moleculeAtoms);
}

GroupState Component::deriveFragmentState(std::size_t fragmentIndex, std::span<const Atom> moleculeAtoms) const
{
  return fragmentGraph.fragments[fragmentIndex].deriveState(moleculeAtoms);
}

void Component::computeRigidProperties()
{
  double3 com{};
  double total_mass{};
  for (auto &[atom, mass] : definedAtoms)
  {
    com += mass * atom.position;
    total_mass += mass;
  }
  if (total_mass > 0.0)
  {
    com = com / total_mass;
  }
  else
  {
    // massless pseudo-atoms (a probe): the geometric centre stands in for the centre of mass
    com = double3{};
    for (auto& [atom, mass] : definedAtoms) com += atom.position;
    com = com / static_cast<double>(definedAtoms.size());
  }

  double3x3 inertiaTensor{};
  for (auto &[atom, mass] : definedAtoms)
  {
    double3 dr = atom.position - com;
    inertiaTensor.ax += mass * dr.x * dr.x;
    inertiaTensor.bx += mass * dr.y * dr.x;
    inertiaTensor.cx += mass * dr.z * dr.x;
    inertiaTensor.ay += mass * dr.x * dr.y;
    inertiaTensor.by += mass * dr.y * dr.y;
    inertiaTensor.cy += mass * dr.z * dr.y;
    inertiaTensor.az += mass * dr.x * dr.z;
    inertiaTensor.bz += mass * dr.y * dr.z;
    inertiaTensor.cz += mass * dr.z * dr.z;
  }

  // the local body frame is taken to be that in which the rotational inertia tensor is diagonal
  double3 eigenvalues{};
  double3x3 eigenvectors{};
  inertiaTensor.EigenSystemSymmetric(eigenvalues, eigenvectors);

  inertiaVector = double3{0.0, 0.0, 0.0};
  atoms.clear();
  for (auto [atom, mass] : definedAtoms)
  {
    double3 dr = atom.position - com;
    double3 pos = eigenvectors.transpose() * dr;
    if (std::abs(pos.x) < 1e-8) pos.x = 0.0;
    if (std::abs(pos.y) < 1e-8) pos.y = 0.0;
    if (std::abs(pos.z) < 1e-8) pos.z = 0.0;

    inertiaVector.x += mass * (pos.y * pos.y + pos.z * pos.z);
    inertiaVector.y += mass * (pos.x * pos.x + pos.z * pos.z);
    inertiaVector.z += mass * (pos.x * pos.x + pos.y * pos.y);

    // correct the position
    atom.position = pos;
    atoms.push_back(atom);
  }

  // set axis system: Ixx >= Iyy >= Izz
  double rot_xyz = std::max({inertiaVector.x, inertiaVector.y, inertiaVector.z});
  if (rot_xyz >= inertiaVector.x)
  {
    if (inertiaVector.y >= rot_xyz)
    {
      for (auto &atom : atoms)
      {
        double temp = atom.position.x;
        atom.position.x = atom.position.y;
        atom.position.y = -temp;
      }
      inertiaVector.y = inertiaVector.x;
      inertiaVector.x = rot_xyz;
    }
    else if (inertiaVector.z >= rot_xyz)
    {
      for (auto &atom : atoms)
      {
        double temp = atom.position.x;
        atom.position.x = atom.position.z;
        atom.position.z = -temp;
      }
      inertiaVector.z = inertiaVector.x;
      inertiaVector.x = rot_xyz;
    }
  }
  if (inertiaVector.z > inertiaVector.y)
  {
    for (auto &atom : atoms)
    {
      double temp = atom.position.y;
      atom.position.y = atom.position.z;
      atom.position.z = -temp;
    }
    double temp = inertiaVector.z;
    inertiaVector.z = inertiaVector.y;
    inertiaVector.y = temp;
  }

  // A principal moment is taken as zero when it is small against the sum of the three; a body whose moments sum
  // to (next to) nothing is a point. The threshold used to have an absolute floor, 1e-5 times at least 1e-2: for a
  // small body (a sum of the moments below 1e-2, in reduced units or with atoms close together) the floor could lie
  // above two of the moments and below the third, which gave a rigid body with one rotational degree of freedom.
  // There is none: the largest moment is at most the sum of the other two, so that with a threshold relative to
  // the sum the moments below it number none (non-linear), one (linear) or three (a point).
  const double sumOfMoments = inertiaVector.x + inertiaVector.y + inertiaVector.z;
  const bool pointMass = !(sumOfMoments > 1.0e-12);
  const double rotlim = 1.0e-5 * sumOfMoments;
  const bool zeroX = pointMass || inertiaVector.x < rotlim;
  const bool zeroY = pointMass || inertiaVector.y < rotlim;
  const bool zeroZ = pointMass || inertiaVector.z < rotlim;

  inverseInertiaVector.x = zeroX ? 0.0 : 1.0 / inertiaVector.x;
  inverseInertiaVector.y = zeroY ? 0.0 : 1.0 / inertiaVector.y;
  inverseInertiaVector.z = zeroZ ? 0.0 : 1.0 / inertiaVector.z;

  // an axis without rotational degree of freedom is exactly one that the integrator does not rotate about
  std::size_t index = 0;
  if (zeroX) ++index;
  if (zeroY) ++index;
  if (zeroZ) ++index;

  if(rigid)
  {
    translationalDegreesOfFreedom = 3;
    rotationalDegreesOfFreedom = 3 - index;

    // Three vanishing principal moments is a point mass. Shape is only NonLinear, Linear, and Point.
    shapeType = index >= 3 ? Component::Shape::Point : static_cast<Component::Shape>(index);
  }
  else
  {
    translationalDegreesOfFreedom = 3 * definedAtoms.size();
    rotationalDegreesOfFreedom = 0;
    shapeType = Component::Shape::NonLinear;
  }
}

std::vector<Atom> Component::rotatePositions(const simd_quatd &q) const
{
  double3x3 rotationMatrix = double3x3::buildRotationMatrixInverse(q);
  std::vector<Atom> rotatedAtoms{};
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    Atom a = atoms[i];
    a.position = atoms[startingBead].position + rotationMatrix * (atoms[i].position - atoms[startingBead].position);
    rotatedAtoms.push_back(a);
  }
  return rotatedAtoms;
}

Molecule Component::createMoleculeRecord(std::span<const Atom> moleculeAtoms) const
{
  // The masses of the atoms as they are now: a reaction of the polymerization retypes atoms, also to a pseudo atom
  // of another mass, and the record of such a molecule had the centre and the mass of the unreacted monomer. For a
  // molecule of the component's own types these are the masses of the definition, and their sum is 'totalMass'.
  double3 com{};
  double summedMass{};
  bool retyped = false;
  for (std::size_t i = 0; i != moleculeAtoms.size(); ++i)
  {
    const double mass = atomMass(i, moleculeAtoms[i]);
    retyped = retyped || mass != definedAtoms[i].second;
    com += mass * moleculeAtoms[i].position;
    summedMass += mass;
  }
  const double moleculeMass = retyped ? summedMass : totalMass;
  if (moleculeMass > 0.0)
  {
    com = com / moleculeMass;
  }
  else
  {
    // a massless (dummy or probe) molecule has no centre of mass: the geometric centre, as getCenterOfMass
    com = double3{};
    for (const Atom& atom : moleculeAtoms) com += atom.position;
    com = com / static_cast<double>(moleculeAtoms.size());
  }

  simd_quatd orientation(0.0, 0.0, 0.0, 1.0);
  if (rigid && moleculeAtoms.size() > 1)
  {
    // 'atoms' is the COM-centered principal-frame reference geometry, so the Procrustes fit returns
    // R with p_i - com = R * atoms[i].position. The stored quaternion follows the rigid-molecule
    // convention p = com + buildRotationMatrixInverse(q) * atoms[i].position, so
    // buildRotationMatrixInverse(q) = R and q is the quaternion of R.
    std::vector<double3> referencePositions(moleculeAtoms.size());
    std::vector<double3> labPositions(moleculeAtoms.size());
    for (std::size_t i = 0; i != moleculeAtoms.size(); ++i)
    {
      referencePositions[i] = atoms[i].position;
      labPositions[i] = moleculeAtoms[i].position;
    }
    double3x3 rotation =
        double3x3::computeRotationMatrix(double3(0.0, 0.0, 0.0), referencePositions, com, labPositions);
    orientation = rotation.quaternion().normalized();
  }

  return Molecule(com, orientation, moleculeMass, static_cast<std::size_t>(moleculeAtoms.front().componentId),
                  moleculeAtoms.size());
}

double3 Component::computeCenterOfMass(std::span<Atom> atom_list) const
{
  double3 com{};
  double3 centroid{};
  double total_mass{};
  for (std::size_t i = 0; i != definedAtoms.size(); ++i)
  {
    // the mass of the atom as it is now, which a reaction of the polymerization can have changed with its type
    // (the masses of the definition gave the centre of the unreacted monomer, in the movies and the flexible moves)
    const double mass = atomMass(i, atom_list[i]);
    com += mass * atom_list[i].position;
    centroid += atom_list[i].position;
    total_mass += mass;
  }
  // A massless (dummy or probe) molecule has no centre of mass: the geometric centre, as the molecule record has
  // it. The origin was returned, which every such molecule shares: a volume change scaled none of them and the
  // movie writer moved them all by the same lattice vector.
  if (total_mass > 0.0) return com / total_mass;
  return definedAtoms.empty() ? double3{} : centroid / static_cast<double>(definedAtoms.size());
}

std::string Component::printStatus(std::size_t componentId, const ForceField &forceField, double inputPressure) const
{
  std::ostringstream stream;

  std::print(stream, "Component {} [{}]\n\n", componentId, name);

  if (type == Component::Type::Adsorbate)
  {
    std::print(stream, "    Type: Adsorbate\n\n");
  }
  else if (type == Component::Type::Cation)
  {
    std::print(stream, "    Type: Cation\n\n");
  }

  std::print(stream, "    Critical temperature:  {} [{}]\n", criticalTemperature, Units::unitOfTemperatureString);
  std::print(stream, "    Critical pressure:     {} [{}]\n", criticalPressure, Units::unitOfPressureString);
  std::print(stream, "    Acentric factor:       {} [-]\n\n", acentricFactor);

  for (const auto& d : bondDipoles)
    std::print(stream, "    Bond dipole {} -> {}: {} [{}]\n", d.A, d.B, d.magnitude * Units::DebyeConversionFactor,
               Units::unitOfDebyeString);

  if(swappable)
  {
    std::print(stream, "    Mol-fraction:                 {} [-]\n", molFraction);
    std::print(stream << std::boolalpha, "    Swappable:                   {}\n\n", swappable);
    std::print(stream, "    Mass:                         {} [-]\n", totalMass);
    std::print(stream, "    Fugacity:                     {} [Pa]\n",
               molFraction * fugacityCoefficient.value_or(1.0) * inputPressure);
    if (fugacityCoefficient.has_value())
    {
      std::print(stream, "    Fugacity coefficient:         {} [-]\n", fugacityCoefficient.value());
    }
    std::print(stream, "    Bulk fluid density:           {} [-]\n", bulkFluidDensity);
    std::print(stream, "    Compressibility:              {} [-]\n", compressibility);
    std::print(stream, "    Excess molecules:             {} [-]\n\n", amountOfExcessMolecules);
  }
  else
  {
    std::print(stream << std::boolalpha, "    Swappable:                   {}\n\n", swappable);
  }

  std::print(stream, "    Number Of Atoms:              {}\n", atoms.size());
  std::print(stream, "    CBMC starting bead:           {}\n", startingBead);
  if (forceField.settings.useRecoilGrowth && atoms.size() >= 2 && !rigid)
  {
    // Which openness reference the recoil-growth open/closed test measures against (see
    // 'recoilReferenceStepEnergies'); the fallback is valid but loses the strain compensation.
    if (recoilReferenceConformations.empty())
    {
      std::print(stream, "    Recoil-growth reference:      declared geometry (no ideal-gas reference conformations)\n");
    }
    else
    {
      std::print(stream, "    Recoil-growth reference:      {} ideal-gas conformations\n",
                 recoilReferenceConformations.size());
    }
  }
  if (idealGasRosenbluthWeight.has_value())
  {
    std::print(stream, "    Ideal gas Rosenbluth weight:  {:10.8f}\n", idealGasRosenbluthWeight.value());
    std::print(stream, "    ln ideal gas Rosenbluth weight: {:10.8f}\n", logIdealGasRosenbluthWeight());
    if (idealGasRosenbluthWeightEstimate.has_value())
    {
      const IdealGasRosenbluthWeightEstimate& estimate = idealGasRosenbluthWeightEstimate.value();
      if (rigid || atoms.size() <= 1uz)
      {
        std::print(stream,
                   "                                  known at {} K from its one conformation (a weight in the input\n"
                   "                                  is not used)\n",
                   estimate.temperature);
      }
      else
      {
      std::print(stream, "                                  computed at {} K from {} grows of the isolated molecule\n",
                 estimate.temperature, estimate.numberOfGrows);
      std::print(stream, "                                  relative standard error {:.2e}{}\n", estimate.relativeError,
                 estimate.converged ? "" : " (WARNING: above the tolerance; give 'IdealGasRosenbluthWeight')");
      }
    }
    if (logInsertionNormalization.has_value())
    {
      std::print(stream, "    ln ideal-gas normalization:   {:10.8f} (relative to the other temperatures)\n",
                 logInsertionNormalization.value());
    }
  }
  else if (!rigid && atoms.size() > 1uz &&
           std::ranges::any_of(std::array{Move::Types::SwapCBMC, Move::Types::SwapMultiTrialCBMC,
                                          Move::Types::SwapCBCFCMC, Move::Types::IdentityChangeCBMC,
                                          Move::Types::PairSwapCBMC, Move::Types::PairSwapCBCFCMC,
                                          Move::Types::GroupSwapCBMC, Move::Types::GroupSwapCBCFCMC},
                               [&](Move::Types move) { return mc_moves_probabilities.getProbability(move) > 0.0; }))
  {
    // not given, it is taken as one: said here, since the loading then belongs to another fugacity
    std::print(stream, "    Ideal gas Rosenbluth weight:  1 (not given: the configurational-bias insertions of this\n"
                       "                                  flexible molecule sample the fugacity divided by its\n"
                       "                                  ideal-gas Rosenbluth weight; set 'IdealGasRosenbluthWeight')\n");
  }
  if (crossSection.has_value())
  {
    std::print(stream, "    Cross-section (BET):          {:10.4f} [Å²]\n", crossSection.value());
  }
  if (liquidVolume.has_value())
  {
    std::print(stream, "    Liquid volume (Gurvich):      {:10.4f} [Å³/molecule]\n", liquidVolume.value());
  }
  if (saturationPressure.has_value())
  {
    std::print(stream, "    Saturation pressure P0:       {:10.4f} [Pa]\n", saturationPressure.value());
  }
  if (lnPartitionFunction != 0.0)
  {
    std::print(stream, "    Ln partition function:        {:10.4f} [ln(q/V) with q/V in A^-3]\n", lnPartitionFunction);
  }
  for (std::size_t i = 0; i != atoms.size(); ++i)
  {
    std::size_t atomType = static_cast<std::size_t>(atoms[i].type);
    std::string atomTypeString = forceField.pseudoAtoms[atomType].name;
    std::print(stream, "    {:3d}: {:6} position {:8.5f} {:8.5f} {:8.5f}, charge {:8.5f}\n", i, atomTypeString,
               atoms[i].position.x, atoms[i].position.y, atoms[i].position.z, atoms[i].charge);
  }
  std::print(stream, "    Diagonalized inertia-vector:      {:10.8f} {:10.8f} {:10.8f}\n", inertiaVector.x,
             inertiaVector.y, inertiaVector.z);
  std::print(stream, "    Translational degrees of freedom: {}\n", translationalDegreesOfFreedom);
  std::print(stream, "    Rotational degrees of freedom:    {}\n", rotationalDegreesOfFreedom);
  switch (shapeType)
  {
    case Shape::NonLinear:
      std::print(stream, "    Shape of the molecule is: 'Non-linear'\n");
      break;
    case Shape::Linear:
      std::print(stream, "    Shape of the molecule is: 'Linear'\n");
      break;
    case Shape::Point:
      std::print(stream, "    Shape of the molecule is: 'Point-particle'\n");
      break;
  }
  std::print(stream, "    Net-charge:      {:12.8f} [e]\n", netCharge);
  std::print(stream, "\n");

  const std::vector<double> normalizedProbabilities = mc_moves_probabilities.normalizedMap();
  std::print(stream, "    Move probabilities:\n");
  for (std::size_t i = 0; i < normalizedProbabilities.size(); ++i)
  {
    std::print(stream, "    {:<30} {:8.6f} [-]\n", Move::moveNames[i] + ":", normalizedProbabilities[i]);
  }
  std::print(stream, "\n");

  std::print(stream, "    number of blocking-pockets: {}{}\n", blockingPockets.size(),
             automaticBlockingPockets ? " (still to be computed from the framework)" : "");
  for (std::size_t i = 0; i < blockingPockets.size(); ++i)
  {
    std::print(stream, "        fractional s_x,s_y,s_z: {},{},{} radius: {}\n", blockingPockets[i].x,
               blockingPockets[i].y, blockingPockets[i].z, blockingPockets[i].w);
  }
  std::print(stream, "\n");

  std::print(stream, "    molecule is modelled as '{}'\n\n", rigid ? "rigid" : "flexible");

  if (!rigid)
  {
    {
      std::print(stream, "    Fragments:\n");
      std::print(stream, "        number of fragments:         {}\n", fragmentGraph.fragments.size());
      std::print(stream, "        rigid-body fragments:        {}\n", fragmentGraph.numberOfRigidFragments());
      std::print(stream, "        closure bonds (rings):       {}\n", fragmentGraph.closureBonds.size());
      std::print(stream << std::boolalpha, "        semi-flexible molecule:      {}\n", isSemiFlexible());
      for (std::size_t i = 0; i < fragmentGraph.fragments.size(); ++i)
      {
        const Fragment &fragment = fragmentGraph.fragments[i];
        const std::string fragmentType = fragment.isRigidBody() ? "Rigid" : "Flexible";

        std::ostringstream atomList;
        std::ostringstream atomTypeList;
        for (std::size_t j = 0; j < fragment.atoms.size(); ++j)
        {
          if (j != 0)
          {
            std::print(atomList, " ");
            std::print(atomTypeList, " ");
          }
          const std::size_t atomIndex = fragment.atoms[j];
          std::print(atomList, "{}", atomIndex);
          const std::size_t atomType = static_cast<std::size_t>(atoms[atomIndex].type);
          std::print(atomTypeList, "{}", forceField.pseudoAtoms[atomType].name);
        }

        std::print(stream, "        fragment {:3d}: {:8}  atoms: [{}]  types: [{}]\n", i, fragmentType,
                   atomList.str(), atomTypeList.str());
        if (fragment.isRigidBody())
        {
          std::print(stream, "                   mass: {:10.5f}  rotational DOF: {}\n", fragment.mass,
                     fragment.rotationalDegreesOfFreedom);
        }
      }
      std::print(stream, "\n");
    }

    std::print(stream, "    connectivity:\n");
    std::print(stream, "{}\n", connectivityTable.print("        "));

    std::size_t number_of_total_bonds = connectivityTable.findAllBonds().size();
    std::print(stream, "    number of bond potentials: {} (out of {})\n", intraMolecularPotentials.bonds.size(),
               number_of_total_bonds);
    for (std::size_t i = 0; i < intraMolecularPotentials.bonds.size(); ++i)
    {
      std::print(stream, "{}", wrapText(intraMolecularPotentials.bonds[i].print(), "        ", "            "));
    }
    std::print(stream, "\n");

    if (!intraMolecularPotentials.ureyBradleys.empty())
    {
      std::print(stream, "    number of Urey-Bradley potentials: {}\n", intraMolecularPotentials.ureyBradleys.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.ureyBradleys.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.ureyBradleys[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bends.empty())
    {
      std::size_t number_of_total_bends = connectivityTable.findAllBends().size();
      std::print(stream, "    number of bend potentials: {} (out of {})\n", intraMolecularPotentials.bends.size(),
                 number_of_total_bends);
      for (std::size_t i = 0; i < intraMolecularPotentials.bends.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.bends[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.inversionBends.empty())
    {
      std::print(stream, "    number of inversion-bend potentials: {}\n",
                 intraMolecularPotentials.inversionBends.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.inversionBends.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.inversionBends[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.outOfPlaneBends.empty())
    {
      std::print(stream, "    number of out-of-plane bend potentials: {}\n",
                 intraMolecularPotentials.outOfPlaneBends.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.outOfPlaneBends.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.outOfPlaneBends[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.torsions.empty())
    {
      std::size_t number_of_total_torsions = connectivityTable.findAllTorsions().size();
      std::print(stream, "    number of torsion potentials: {} (out of {})\n", intraMolecularPotentials.torsions.size(),
                 number_of_total_torsions);
      for (std::size_t i = 0; i < intraMolecularPotentials.torsions.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.torsions[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.improperTorsions.empty())
    {
      std::print(stream, "    number of improper-torsion potentials: {}\n",
                 intraMolecularPotentials.improperTorsions.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.improperTorsions.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.improperTorsions[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bondBonds.empty())
    {
      std::print(stream, "    number of bond-bond potentials: {}\n", intraMolecularPotentials.bondBonds.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.bondBonds.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.bondBonds[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bondBends.empty())
    {
      std::print(stream, "    number of bond-bend potentials: {}\n", intraMolecularPotentials.bondBends.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.bondBends.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.bondBends[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bondTorsions.empty())
    {
      std::print(stream, "    number of bond-torsion potentials: {}\n", intraMolecularPotentials.bondTorsions.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.bondTorsions.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.bondTorsions[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bendBends.empty())
    {
      std::print(stream, "    number of bend-bend potentials: {}\n", intraMolecularPotentials.bendBends.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.bendBends.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.bendBends[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.bendTorsions.empty())
    {
      std::print(stream, "    number of bend-torsion potentials: {}\n", intraMolecularPotentials.bendTorsions.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.bendTorsions.size(); ++i)
      {
        std::print(stream, "{}",
                   wrapText(intraMolecularPotentials.bendTorsions[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    if (!intraMolecularPotentials.cmaps.empty())
    {
      std::print(stream, "    number of CMAP maps: {}\n", intraMolecularPotentials.cmapMaps.size());
      for (const CMAPMap &map : intraMolecularPotentials.cmapMaps)
      {
        std::print(stream, "{}", wrapText(map.print(), "        ", "            "));
      }
      std::print(stream, "    number of CMAP potentials: {}\n", intraMolecularPotentials.cmaps.size());
      for (std::size_t i = 0; i < intraMolecularPotentials.cmaps.size(); ++i)
      {
        std::print(stream, "{}", wrapText(intraMolecularPotentials.cmaps[i].print(), "        ", "            "));
      }
      std::print(stream, "\n");
    }

    std::print(stream, "{}", intraMolecularPotentials.exclusions.printStatus());
    std::print(stream, "    1-4 scaling: Van der Waals {:g}, Coulomb {:g}\n", intra14VanDerWaalsScaling,
               intra14ChargeChargeScaling);
    std::print(stream, "    number of intramolecular Van der Waals pairs: {}\n",
               intraMolecularPotentials.numberOfVanDerWaalsPairs());
    std::print(stream, "    number of intramolecular Coulomb pairs: {}\n",
               intraMolecularPotentials.numberOfCoulombPairs());
    std::print(stream, "\n");

    if (!partialReinsertionFixedAtoms.empty())
    {
      std::print(stream, "    number of partial-reinsertion moves: {}\n", partialReinsertionFixedAtoms.size());
      for (std::size_t i = 0; i < partialReinsertionFixedAtoms.size(); ++i)
      {
        std::stringstream result{};
        std::copy(partialReinsertionFixedAtoms[i].begin(), partialReinsertionFixedAtoms[i].end(), 
                  std::ostream_iterator<std::size_t>(result, " "));
        std::print(stream, "        fixed atoms: {}\n", result.str());
      }
      std::print(stream, "\n");
    }
    if (!identityChanges.empty())
    {
      std::stringstream result{};
      std::copy(identityChanges.begin(), identityChanges.end(), std::ostream_iterator<std::size_t>(result, " "));
      std::print(stream, "    identity changes: {}\n", result.str());
    }
    if (!gibbsIdentityChanges.empty())
    {
      std::stringstream result{};
      std::copy(gibbsIdentityChanges.begin(), gibbsIdentityChanges.end(),
                std::ostream_iterator<std::size_t>(result, " "));
      std::print(stream, "    gibbs identity changes: {}\n", result.str());
    }
  }

  return stream.str();
}

namespace
{
// Compact "a-b, c, d-e" rendering of a sorted index list.
std::string formatIndexRanges(std::span<const std::size_t> indices)
{
  std::string result;
  for (std::size_t i = 0; i < indices.size();)
  {
    std::size_t j = i;
    while (j + 1 < indices.size() && indices[j + 1] == indices[j] + 1) ++j;
    if (!result.empty()) result += ", ";
    result += (j > i) ? std::format("{}-{}", indices[i], indices[j]) : std::format("{}", indices[i]);
    i = j + 1;
  }
  return result;
}

const std::array<Move::Types, 4> kSubMoveReportingMoves{Move::Types::PartialReinsertionCBMC, Move::Types::Reptation,
                                                        Move::Types::Pivot, Move::Types::PivotCBMC};
}  // namespace

std::vector<std::string> Component::subMoveLabels(Move::Types move) const
{
  std::vector<std::string> labels;
  switch (move)
  {
    case Move::Types::PartialReinsertionCBMC:
      for (const std::vector<std::size_t> &fixedAtoms : partialReinsertionFixedAtoms)
      {
        std::vector<bool> isFixed(atoms.size(), false);
        for (std::size_t atom : fixedAtoms)
        {
          if (atom < atoms.size()) isFixed[atom] = true;
        }
        std::vector<std::size_t> regrown;
        for (std::size_t atom = 0; atom != atoms.size(); ++atom)
        {
          if (!isFixed[atom]) regrown.push_back(atom);
        }
        labels.push_back(std::format("regrows {} atoms: {}", regrown.size(), formatIndexRanges(regrown)));
      }
      break;
    case Move::Types::Reptation:
      labels.push_back("forward (head unit removed, regrown at the tail)");
      labels.push_back("backward (tail unit removed, regrown at the head)");
      break;
    case Move::Types::Pivot:
    case Move::Types::PivotCBMC:
      for (const PivotBond &pivotBond : pivotBonds())
      {
        labels.push_back(std::format("bond {}-{}, rotates {} atoms", pivotBond.bond[0], pivotBond.bond[1],
                                     pivotBond.rotatedAtoms.size()));
      }
      break;
    default:
      break;
  }
  return labels;
}

std::string Component::writeSubMoveStatistics() const
{
  std::ostringstream stream;
  for (Move::Types move : kSubMoveReportingMoves)
  {
    const SubMoveStatistics &sub = mc_moves_statistics.subMoveStatistics(move);
    if (sub.empty()) continue;
    std::print(stream, "{}", sub.write(Move::moveNames[std::to_underlying(move)], subMoveLabels(move)));
  }
  return stream.str();
}

nlohmann::json Component::jsonSubMoveStatistics() const
{
  nlohmann::json status;
  for (Move::Types move : kSubMoveReportingMoves)
  {
    const SubMoveStatistics &sub = mc_moves_statistics.subMoveStatistics(move);
    if (sub.empty()) continue;
    status[Move::moveNames[std::to_underlying(move)]] = sub.json(subMoveLabels(move));
  }
  return status;
}

nlohmann::json Component::jsonStatus() const
{
  nlohmann::json status;

  status["name"] = name;
  status["criticalTemperature"] = criticalTemperature;
  status["criticalPressure"] = criticalPressure;
  status["acentricFactor"] = acentricFactor;
  status["molFraction"] = molFraction;
  status["swappable"] = swappable;
  status["mass"] = totalMass;
  status["n_atoms"] = atoms.size();
  for (const auto& d : bondDipoles)
    status["bondDipoles"].push_back({d.A, d.B, d.magnitude * Units::DebyeConversionFactor});
  status["cbmcStartingBead"] = startingBead;
  status["diagonalizedInertiaVector"] = inertiaVector;
  status["translationalDOF"] = translationalDegreesOfFreedom;
  status["rotationalDOF"] = rotationalDegreesOfFreedom;
  status["netCharge"] = netCharge;

  if (fugacityCoefficient.has_value())
  {
    status["fugacityCoefficient"] = fugacityCoefficient.value();
  }

  if (lnPartitionFunction != 0.0)
  {
    status["lnPartitionFunction"] = lnPartitionFunction;
  }

  switch (shapeType)
  {
    case Shape::NonLinear:
      status["shape"] = "nonlinear";
      break;
    case Shape::Linear:
      status["shape"] = "linear";
      break;
    case Shape::Point:
      status["shape"] = "point-particle";
      break;
  }

  nlohmann::json moves;
  std::vector<double> normalizedProbabilities = mc_moves_probabilities.normalizedMap();
  status["moveProbabilities"] = normalizedProbabilities;

  status["n_bonds"] = intraMolecularPotentials.bonds.size();
  std::vector<std::string> bondTypes(intraMolecularPotentials.bonds.size());
  for (std::size_t i = 0; i < intraMolecularPotentials.bonds.size(); ++i)
  {
    bondTypes[i] = intraMolecularPotentials.bonds[i].print();
  }
  status["bondTypes"] = bondTypes;
  return status;
}

std::vector<Atom> Component::copiedAtoms(std::span<Atom> molecule) const
{
  std::vector<Atom> copied_atoms(molecule.begin(), molecule.end());
  for (std::size_t i = 0; i != atoms.size(); ++i)
  {
    copied_atoms[i].position = molecule[i].position - molecule[startingBead].position;
  }
  return copied_atoms;
}

std::pair<Molecule, std::vector<Atom>> Component::translate(const Molecule &molecule, std::span<Atom> molecule_atoms,
                                                            double3 displacement) const
{
  std::vector<Atom> trialAtoms(molecule_atoms.begin(), molecule_atoms.end());
  Molecule trialMolecule = molecule;

  if (rigid)
  {
    simd_quatd q = trialMolecule.orientation;
    double3x3 M = double3x3::buildRotationMatrixInverse(q);

    trialMolecule.centerOfMassPosition += displacement;
    double3 com = trialMolecule.centerOfMassPosition;
    for (std::size_t i = 0; i != trialAtoms.size(); ++i)
    {
      trialAtoms[i].position = com + M * atoms[i].position;
    }
  }
  else
  {
    trialMolecule.centerOfMassPosition += displacement;
    for (Atom &atom : trialAtoms)
    {
      atom.position += displacement;
    }
  }

  return {trialMolecule, trialAtoms};
}

std::pair<Molecule, std::vector<Atom>> Component::rotate(const Molecule &molecule, std::span<Atom> molecule_atoms,
                                                         simd_quatd rotation) const
{
  std::vector<Atom> trialAtoms(molecule_atoms.begin(), molecule_atoms.end());
  Molecule trialMolecule = molecule;

  if (rigid)
  {
    // normalized: the rotation matrix below is that of a unit quaternion, and the product of many rotations drifts
    // off the unit sphere, which stretched and sheared the rigid geometry over a long run
    simd_quatd q = (rotation * trialMolecule.orientation).normalized();
    double3x3 M = double3x3::buildRotationMatrixInverse(q);

    trialMolecule.orientation = q;
    double3 com = trialMolecule.centerOfMassPosition;
    for (std::size_t i = 0; i != trialAtoms.size(); ++i)
    {
      trialAtoms[i].position = com + M * atoms[i].position;
    }
  }
  else
  {
    double3x3 rotationMatrix = double3x3(rotation);
    for (std::size_t i = 0; i < trialAtoms.size(); ++i)
    {
      trialAtoms[i].position = rotationMatrix * (molecule_atoms[i].position - molecule_atoms[startingBead].position) +
                               molecule_atoms[startingBead].position;
    }

    // A flexible molecule is rotated rigidly about its starting bead, not its center of mass, so the
    // center-of-mass moves. Recompute it from the rotated atoms to keep the stored center-of-mass consistent
    // with the atom positions (it is otherwise stale after an accepted rotation).
    trialMolecule.centerOfMassPosition = computeCenterOfMass(trialAtoms);
  }

  return {trialMolecule, trialAtoms};
}


ConnectivityTable Component::readConnectivityTable(std::size_t size,
                                                   const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  ConnectivityTable table(size);

  if (parsed_data.contains("Connectivity"))
  {
    for (auto &[_, item] : parsed_data["Connectivity"].items())
    {
      if (!item.is_array())
      {
        throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
      }

      if (item.size() != 2)
      {
        throw std::runtime_error(
            std::format("[Component reader]: item {} must be an array with two unsigned integers.\n", item.dump()));
      }

      try
      {
        std::vector<std::size_t> identifiers = item.get<std::vector<std::size_t>>();

        // (an index past the atoms, a table that counts from one, wrote past the end of the table)
        if (identifiers[0] >= size || identifiers[1] >= size)
        {
          throw std::runtime_error(
              std::format("atom index out of range: the molecule has {} atoms, counted from 0", size));
        }
        if (identifiers[0] == identifiers[1])
        {
          throw std::runtime_error("an atom can not be bonded to itself");
        }
        table[identifiers[0], identifiers[1]] = true;
        table[identifiers[1], identifiers[0]] = true;
      }
      catch (std::exception const &e)
      {
        throw std::runtime_error(std::format("Error in connectivities ({}): {}\n", item.dump(), e.what()));
      }
    }
  }
  return table;
}

// The checks of an entry '[[identifiers], "TYPE", [parameters]]' of the bonded terms of a molecule file, made before
// anything in it is indexed.
//
// The identifiers were indexed as they came: a list shorter than the term needs was read past its end, and a list
// of neither names nor atom indices (a negative or fractional index) made the entry match nothing without a word.
// The parameters were taken from whatever was there: something that is no list gave no parameters, and a list
// shorter than the potential needs was filled up with zeros (a spring without its length, say) while a longer one
// was cut off, since the potentials copy what fits. The number of parameters is now the one of the potential, as
// the reader of the framework terms and the Python interface already ask.
static void requireIdentifierList(const nlohmann::basic_json<nlohmann::raspa_map> &identifiers, std::size_t count)
{
  if (!identifiers.is_array() || identifiers.size() != count)
  {
    throw std::runtime_error(std::format(
        "the first element must be a list of {} identifiers (pseudo-atom names, or atom indices counted from 0), "
        "got {}",
        count, identifiers.dump()));
  }
  const bool names =
      std::all_of(identifiers.begin(), identifiers.end(), [](const auto &value) { return value.is_string(); });
  const bool indices = std::all_of(identifiers.begin(), identifiers.end(),
                                   [](const auto &value) { return value.is_number_unsigned(); });
  if (!names && !indices)
  {
    throw std::runtime_error(std::format(
        "the identifiers must be all pseudo-atom names or all atom indices (integers counted from 0), got {}",
        identifiers.dump()));
  }
}

// (the number of parameters of the potential named 'name'; nothing for a name that is no potential, which is
// refused where the potential is made)
template <typename TypeEnum, std::size_t M>
static std::optional<std::size_t> numberOfParametersOfPotential(
    const std::map<std::string, TypeEnum, caseInsensitiveComparator> &definitionForString,
    const std::array<std::size_t, M> &numberOfParameters, const std::string &name)
{
  const auto definition = definitionForString.find(name);
  if (definition == definitionForString.end()) return std::nullopt;
  const std::size_t index = static_cast<std::size_t>(std::to_underlying(definition->second));
  if (index >= M) return std::nullopt;
  return numberOfParameters[index];
}

// Whether a list shorter than the potential takes is a complete one. It is for the polynomial in cos(phi) of a
// torsion: the coefficients that are left out are those of the higher powers, and zero (a polynomial of lower
// degree). The LAMMPS styles 'nharmonic' and 'multi/harmonic' are handed over that way.
template <typename TypeEnum>
static bool trailingParametersMayBeLeftOut(
    [[maybe_unused]] const std::map<std::string, TypeEnum, caseInsensitiveComparator> &definitionForString,
    [[maybe_unused]] const std::string &name)
{
  if constexpr (std::is_same_v<TypeEnum, TorsionType>)
  {
    const auto definition = definitionForString.find(name);
    return definition != definitionForString.end() && definition->second == TorsionType::Polynomial;
  }
  else
  {
    return false;
  }
}

static std::vector<double> readPotentialParameterList(const nlohmann::basic_json<nlohmann::raspa_map> &parameters,
                                                      std::optional<std::size_t> expected,
                                                      bool trailingMayBeLeftOut = false)
{
  if (!parameters.is_array() ||
      !std::all_of(parameters.begin(), parameters.end(), [](const auto &value) { return value.is_number(); }))
  {
    throw std::runtime_error(
        std::format("the third element must be the list of the parameters (numbers), got {}", parameters.dump()));
  }
  if (expected.has_value() &&
      (parameters.size() > *expected || (parameters.size() < *expected && !trailingMayBeLeftOut)))
  {
    throw std::runtime_error(
        std::format("the potential takes {} parameters, {} were given", *expected, parameters.size()));
  }
  return parameters.get<std::vector<double>>();
}

std::vector<BondPotential> Component::readBondPotentials(const ForceField &forceField,
                                                         const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<BondPotential> bond_potentials{};

  std::vector<std::array<std::size_t, 2>> found_bonds = connectivityTable.findAllBonds();

  // Connectivity edges entirely inside a rigid group carry no bond potential: the geometry of a
  // rigid group is fixed by its reference atoms and is never sampled.
  std::erase_if(found_bonds, [&](const std::array<std::size_t, 2> &ids) { return isInsideRigidFragment(ids); });

  if (parsed_data.contains("Bonds"))
  {
    intraMolecularPotentials.bonds.reserve(found_bonds.size());

    // fill in each of the bonds
    for (const std::array<std::size_t, 2> found_bond : found_bonds)
    {
      // check which bond-definition matches on this definition
      // only one is allowed (no ambiguities)
      bool bond_identified{ false };

      for (auto &[_, item] : parsed_data["Bonds"].items())
      {
        if (!item.is_array())
        {
          throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
        }

        if (item.size() != 3)
        {
          throw std::runtime_error(
              std::format("[Component reader]: item {} must be an array with at least three elements, "
                          "(1) an array with the two identifiers of the bond, (2) the potential type, "
                          "and (3) an array containg the potential parameters\n",
                          item.dump()));
        }

        try
        {
          // parse [1]: the potential name
          std::string potential_name = item[1].get<std::string>();

          // parse [2]: the parameters
          std::vector<double> potential_parameters = readPotentialParameterList(
              item[2], numberOfParametersOfPotential(BondPotential::definitionForString,
                                                     BondPotential::numberOfBondParameters, potential_name));

          // (a list of 2 names or of 2 atom indices, checked before its elements are looked at)
          requireIdentifierList(item[0], 2);

          if (item[0][0].is_string() && item[0][1].is_string())
          {
            std::vector<std::string> identifiers = item[0].get<std::vector<std::string>>();

            std::optional<std::size_t> type_A = forceField.findPseudoAtom(identifiers[0]);
            std::optional<std::size_t> type_B = forceField.findPseudoAtom(identifiers[1]);

            if (!(type_A.has_value() && type_B.has_value()))
            {
              throw std::runtime_error(
                  std::format("[Component reader]: unknown pseudo-atom {} {}\n", identifiers[0], identifiers[1]));
            }

            if ((atoms[found_bond[0]].type == type_A.value() && atoms[found_bond[1]].type == type_B.value()) ||
                (atoms[found_bond[0]].type == type_B.value() && atoms[found_bond[1]].type == type_A.value()))
            {
              if (bond_identified)
              {
                throw std::runtime_error(std::format("Error in Bond-potential: ambiguity in define bond-potential (bond {}-{} matches on multiple definitions)\n",
                      found_bond[0], found_bond[1]));
              }

              bond_identified = true;

              BondPotential bond_potential =
                  BondPotential({found_bond[0], found_bond[1]}, BondPotential::definitionForString.at(potential_name),
                                potential_parameters);
              bond_potentials.push_back(bond_potential);
            }
          }
          else if (item[0][0].is_number_unsigned() && item[0][1].is_number_unsigned())
          {
            std::size_t A = item[0][0].get<std::size_t>();
            std::size_t B = item[0][1].get<std::size_t>();
            if ((found_bond[0] == A && found_bond[1] == B) ||
                (found_bond[0] == B && found_bond[1] == A))
            {
              if (bond_identified)
              {
                throw std::runtime_error(std::format("Error in Bond-potential: ambiguity in define bond-potential (bond {}-{} matches on multiple definitions)\n",
                      found_bond[0], found_bond[1]));
              }

              bond_identified = true;

              // parse using unsigned integer identifiers
              std::vector<std::size_t> bond =
                  item[0].is_array() ? item[0].get<std::vector<std::size_t>>() : std::vector<std::size_t>{};

              BondPotential bond_potential = BondPotential(
                  {bond[0], bond[1]}, BondPotential::definitionForString.at(potential_name), potential_parameters);
              bond_potentials.push_back(bond_potential);
            }
          }

        }
        catch (std::exception const &e)
        {
          throw std::runtime_error(std::format("Error in Bond-potential ({}): {}\n", item.dump(), e.what()));
        }


      }
    }
  }

  if (found_bonds.size() != bond_potentials.size())
  {
    throw std::runtime_error(std::format("Error in Bond-potential: not all bond-potentials defined ({} missing)\n",
                                         found_bonds.size() - bond_potentials.size()));
  }

  return bond_potentials;
}

std::vector<BendPotential> Component::readBendPotentials(const ForceField &forceField,
                                                         const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<BendPotential> bend_potentials{};

  std::vector<std::array<std::size_t, 3>> found_bends = connectivityTable.findAllBends();

  // Bends entirely inside a rigid group are never sampled; their angle is fixed by the rigid geometry.
  std::erase_if(found_bends, [&](const std::array<std::size_t, 3> &ids) { return isInsideRigidFragment(ids); });

  if (parsed_data.contains("Bends"))
  {
    intraMolecularPotentials.bends.reserve(found_bends.size());

    // fill in each of the bends
    for (const std::array<std::size_t, 3> found_bend : found_bends)
    {
      // check which bend-definition matches on this definition
      // only one is allowed (no ambiguities)
      bool bend_identified{ false };

      for (auto &[_, item] : parsed_data["Bends"].items())
      {
        if (!item.is_array())
        {
          throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
        }

        if (item.size() != 3)
        {
          throw std::runtime_error(
              std::format("[Component reader]: item {} must be an array with at least three elements, "
                          "(1) an array with the three identifiers of the bend, (2) the potential type, "
                          "and (3) an array containg the potential parameters\n",
                          item.dump()));
        }

        try
        {
          // parse [1]: the potential name
          std::string potential_name = item[1].get<std::string>();

          // parse [2]: the parameters
          std::vector<double> potential_parameters = readPotentialParameterList(
              item[2], numberOfParametersOfPotential(BendPotential::definitionForString,
                                                     BendPotential::numberOfBendParameters, potential_name));

          // (a list of 3 names or of 3 atom indices, checked before its elements are looked at)
          requireIdentifierList(item[0], 3);

          if (item[0][0].is_string() && item[0][1].is_string() && item[0][2].is_string())
          {
            std::vector<std::string> identifiers = item[0].get<std::vector<std::string>>();

            std::optional<std::size_t> type_A = forceField.findPseudoAtom(identifiers[0]);
            std::optional<std::size_t> type_B = forceField.findPseudoAtom(identifiers[1]);
            std::optional<std::size_t> type_C = forceField.findPseudoAtom(identifiers[2]);

            if (!(type_A.has_value() && type_B.has_value() && type_C.has_value()))
            {
              throw std::runtime_error(
                  std::format("[Component reader]: unknown pseudo-atom {} {} {}\n", identifiers[0], identifiers[1], identifiers[2]));
            }

            if ((atoms[found_bend[0]].type == type_A.value() && atoms[found_bend[1]].type == type_B.value() && atoms[found_bend[2]].type == type_C.value()) ||
                (atoms[found_bend[0]].type == type_C.value() && atoms[found_bend[1]].type == type_B.value() && atoms[found_bend[2]].type == type_A.value()))
            {
              if (bend_identified)
              {
                throw std::runtime_error(std::format("Error in Bend-potential: ambiguity in define bend-potential (bend {}-{}-{} matches on multiple definitions)\n",
                      found_bend[0], found_bend[1], found_bend[2]));
              }

              bend_identified = true;

              BendPotential bend_potential =
                  BendPotential({found_bend[0], found_bend[1], found_bend[2]}, BendPotential::definitionForString.at(potential_name),
                                potential_parameters);
              bend_potentials.push_back(bend_potential);
            }
          }
          else if (item[0][0].is_number_unsigned() && item[0][1].is_number_unsigned() && item[0][2].is_number_unsigned())
          {
            std::size_t A = item[0][0].get<std::size_t>();
            std::size_t B = item[0][1].get<std::size_t>();
            std::size_t C = item[0][2].get<std::size_t>();
            if ((found_bend[0] == A && found_bend[1] == B && found_bend[2] == C) ||
                (found_bend[0] == C && found_bend[1] == B && found_bend[2] == A))
            {
              if (bend_identified)
              {
                throw std::runtime_error(std::format("Error in Bend-potential: ambiguity in define bend-potential (bend {}-{}-{} matches on multiple definitions)\n",
                      found_bend[0], found_bend[1], found_bend[2]));
              }

              bend_identified = true;

              // parse using unsigned integer identifiers
              std::vector<std::size_t> bend =
                  item[0].is_array() ? item[0].get<std::vector<std::size_t>>() : std::vector<std::size_t>{};

              BendPotential bend_potential = BendPotential(
                  {bend[0], bend[1], bend[2]}, BendPotential::definitionForString.at(potential_name), potential_parameters);
              bend_potentials.push_back(bend_potential);
            }
          }

        }
        catch (std::exception const &e)
        {
          throw std::runtime_error(std::format("Error in Bend-potential ({}): {}\n", item.dump(), e.what()));
        }


      }
    }
  }

  if (found_bends.size() != bend_potentials.size())
  {
    throw std::runtime_error(std::format("Error in Bend-potential: not all bend-potentials defined ({} missing)\n",
                                         found_bends.size() - bend_potentials.size()));
  }

  return bend_potentials;
}

std::vector<TorsionPotential> Component::readTorsionPotentials(
    const ForceField &forceField, const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<TorsionPotential> torsion_potentials{};

  std::vector<std::array<std::size_t, 4>> found_torsions = connectivityTable.findAllTorsions();

  // Torsions entirely inside a rigid group are never sampled; their angle is fixed by the rigid geometry.
  std::erase_if(found_torsions, [&](const std::array<std::size_t, 4> &ids) { return isInsideRigidFragment(ids); });

  if (parsed_data.contains("Torsions"))
  {
    intraMolecularPotentials.torsions.reserve(found_torsions.size());

    // fill in each of the torsions
    for (const std::array<std::size_t, 4> found_torsion : found_torsions)
    {
      // check which torsion-definition matches on this definition
      // only one is allowed (no ambiguities)
      bool torsion_identified{ false };

      for (auto &[_, item] : parsed_data["Torsions"].items())
      {
        if (!item.is_array())
        {
          throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
        }

        if (item.size() != 3)
        {
          throw std::runtime_error(
              std::format("[Component reader]: item {} must be an array with at least three elements, "
                          "(1) an array with the four identifiers of the torsion, (2) the potential type, "
                          "and (3) an array containg the potential parameters\n",
                          item.dump()));
        }

        try
        {
          // parse [1]: the potential name
          std::string potential_name = item[1].get<std::string>();

          // parse [2]: the parameters
          std::vector<double> potential_parameters = readPotentialParameterList(
              item[2],
              numberOfParametersOfPotential(TorsionPotential::definitionForString,
                                            TorsionPotential::numberOfTorsionParameters, potential_name),
              trailingParametersMayBeLeftOut(TorsionPotential::definitionForString, potential_name));

          // (a list of 4 names or of 4 atom indices, checked before its elements are looked at)
          requireIdentifierList(item[0], 4);

          if (item[0][0].is_string() && item[0][1].is_string() && item[0][2].is_string() && item[0][3].is_string())
          {
            std::vector<std::string> identifiers = item[0].get<std::vector<std::string>>();

            std::optional<std::size_t> type_A = forceField.findPseudoAtom(identifiers[0]);
            std::optional<std::size_t> type_B = forceField.findPseudoAtom(identifiers[1]);
            std::optional<std::size_t> type_C = forceField.findPseudoAtom(identifiers[2]);
            std::optional<std::size_t> type_D = forceField.findPseudoAtom(identifiers[3]);

            if (!(type_A.has_value() && type_B.has_value() && type_C.has_value() && type_D.has_value()))
            {
              throw std::runtime_error(
                  std::format("[Component reader]: unknown pseudo-atom {} {} {} {}\n", identifiers[0], identifiers[1], identifiers[2], identifiers[3]));
            }

            if ((atoms[found_torsion[0]].type == type_A.value() && atoms[found_torsion[1]].type == type_B.value() && 
                 atoms[found_torsion[2]].type == type_C.value() && atoms[found_torsion[3]].type == type_D.value()) ||
                (atoms[found_torsion[0]].type == type_D.value() && atoms[found_torsion[1]].type == type_C.value() && 
                 atoms[found_torsion[2]].type == type_B.value() && atoms[found_torsion[3]].type == type_A.value()))
            {
              if (torsion_identified)
              {
                throw std::runtime_error(std::format("Error in Torsion-potential: ambiguity in define torsion-potential (torsion {}-{}-{}-{} matches on multiple definitions)\n",
                      found_torsion[0], found_torsion[1], found_torsion[2], found_torsion[3]));
              }

              torsion_identified = true;

              TorsionPotential torsion_potential =
                  TorsionPotential({found_torsion[0], found_torsion[1], found_torsion[2], found_torsion[3]}, TorsionPotential::definitionForString.at(potential_name),
                                potential_parameters);
              torsion_potentials.push_back(torsion_potential);
            }
          }
          else if (item[0][0].is_number_unsigned() && item[0][1].is_number_unsigned() && item[0][2].is_number_unsigned() && item[0][3].is_number_unsigned())
          {
            std::size_t A = item[0][0].get<std::size_t>();
            std::size_t B = item[0][1].get<std::size_t>();
            std::size_t C = item[0][2].get<std::size_t>();
            std::size_t D = item[0][3].get<std::size_t>();
            if ((found_torsion[0] == A && found_torsion[1] == B && found_torsion[2] == C && found_torsion[3] == D) ||
                (found_torsion[0] == D && found_torsion[1] == C && found_torsion[2] == B && found_torsion[3] == A))
            {
              if (torsion_identified)
              {
                throw std::runtime_error(std::format("Error in Torsion-potential: ambiguity in define torsion-potential (torsion {}-{}-{}-{} matches on multiple definitions)\n",
                      found_torsion[0], found_torsion[1], found_torsion[2], found_torsion[3]));
              }

              torsion_identified = true;

              // parse using unsigned integer identifiers
              std::vector<std::size_t> torsion =
                  item[0].is_array() ? item[0].get<std::vector<std::size_t>>() : std::vector<std::size_t>{};

              TorsionPotential torsion_potential = TorsionPotential(
                  {torsion[0], torsion[1], torsion[2], torsion[3]}, TorsionPotential::definitionForString.at(potential_name), potential_parameters);
              torsion_potentials.push_back(torsion_potential);
            }
          }

        }
        catch (std::exception const &e)
        {
          throw std::runtime_error(std::format("Error in Torsion-potential ({}): {}\n", item.dump(), e.what()));
        }


      }
    }
  }

  if (found_torsions.size() != torsion_potentials.size())
  {
    throw std::runtime_error(std::format("Error in Torsion-potential: not all torsion-potentials defined ({} missing)\n",
                                         found_torsions.size() - torsion_potentials.size()));
  }

  return torsion_potentials;
}

// Generic reader for the internal potentials that are explicitly listed in the molecule-file with
// atom indices (Urey-Bradley, inversion bends, improper torsions, and the cross terms). Each JSON
// entry has the form [[id_0, ..., id_{N-1}], "TYPE", [p_0, p_1, ...]].
template <typename PotentialType, std::size_t N, typename TypeEnum, std::size_t M>
static std::vector<PotentialType> readExplicitInternalPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data, const std::string& key,
    const std::map<std::string, TypeEnum, caseInsensitiveComparator>& definitionForString,
    const std::array<std::size_t, M>& numberOfParameters, std::size_t numberOfAtoms)
{
  std::vector<PotentialType> potentials{};

  if (!parsed_data.contains(key)) return potentials;

  for (auto &[_, item] : parsed_data[key].items())
  {
    if (!item.is_array())
    {
      throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
    }

    if (item.size() != 3)
    {
      throw std::runtime_error(
          std::format("[Component reader]: item {} must be an array with three elements, "
                      "(1) an array with the {} identifiers, (2) the potential type, "
                      "and (3) an array containing the potential parameters\n",
                      item.dump(), N));
    }

    try
    {
      // Atom indices only, and whole ones: a fractional index was cut down to the atom before it, and a list that
      // is no list was reported as an error of the JSON library.
      if (!item[0].is_array() || item[0].size() != N ||
          !std::all_of(item[0].begin(), item[0].end(), [](const auto& value) { return value.is_number_unsigned(); }))
      {
        throw std::runtime_error(
            std::format("expected a list of {} atom indices (integers counted from 0), got {}", N, item[0].dump()));
      }
      std::vector<std::size_t> identifiers = item[0].get<std::vector<std::size_t>>();
      if (identifiers.size() != N)
      {
        throw std::runtime_error(std::format("expected {} identifiers, got {}", N, identifiers.size()));
      }
      for (std::size_t identifier : identifiers)
      {
        if (identifier >= numberOfAtoms)
        {
          throw std::runtime_error(
              std::format("identifier {} is outside the molecule of {} atoms (atoms are "
                          "counted from 0)",
                          identifier, numberOfAtoms));
        }
      }

      std::string potential_name = item[1].get<std::string>();
      if (!definitionForString.contains(potential_name))
      {
        throw std::runtime_error(std::format("unknown potential type '{}'", potential_name));
      }

      // (a list of numbers, as many as the potential takes: see 'readPotentialParameterList')
      std::vector<double> potential_parameters = readPotentialParameterList(
          item[2], numberOfParametersOfPotential(definitionForString, numberOfParameters, potential_name),
          trailingParametersMayBeLeftOut(definitionForString, potential_name));

      std::array<std::size_t, N> ids{};
      std::copy(identifiers.begin(), identifiers.end(), ids.begin());

      potentials.push_back(PotentialType(ids, definitionForString.at(potential_name), potential_parameters));
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(std::format("Error in {}-potential ({}): {}\n", key, item.dump(), e.what()));
    }
  }

  return potentials;
}

std::vector<UreyBradleyPotential> Component::readUreyBradleyPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<UreyBradleyPotential, 2>(
      parsed_data, "UreyBradleys", UreyBradleyPotential::definitionForString,
      UreyBradleyPotential::numberOfUreyBradleyParameters, definedAtoms.size());
}

std::vector<InversionBendPotential> Component::readInversionBendPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<InversionBendPotential, 4>(
      parsed_data, "InversionBends", InversionBendPotential::definitionForString,
      InversionBendPotential::numberOfInversionBendParameters, definedAtoms.size());
}

std::vector<OutOfPlaneBendPotential> Component::readOutOfPlaneBendPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  // the out-of-plane bend has no energy yet (it was evaluated as zero, silently): a molecule that lists one is refused
  if (parsed_data.contains("OutOfPlaneBends") && !parsed_data["OutOfPlaneBends"].empty())
  {
    throw std::runtime_error(
        "[Component reader]: 'OutOfPlaneBends' are not implemented (their energy would be zero); use "
        "'InversionBends' or 'ImproperTorsions'\n");
  }
  return {};
}

std::vector<TorsionPotential> Component::readImproperTorsionPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<TorsionPotential, 4>(
      parsed_data, "ImproperTorsions", TorsionPotential::definitionForString,
      TorsionPotential::numberOfTorsionParameters, definedAtoms.size());
}

std::vector<BondBondPotential> Component::readBondBondPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<BondBondPotential, 3>(
      parsed_data, "BondBonds", BondBondPotential::definitionForString, BondBondPotential::numberOfBondBondParameters,
      definedAtoms.size());
}

std::vector<BondBendPotential> Component::readBondBendPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<BondBendPotential, 3>(
      parsed_data, "BondBends", BondBendPotential::definitionForString, BondBendPotential::numberOfBondBendParameters,
      definedAtoms.size());
}

std::vector<BondTorsionPotential> Component::readBondTorsionPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<BondTorsionPotential, 4>(
      parsed_data, "BondTorsions", BondTorsionPotential::definitionForString,
      BondTorsionPotential::numberOfBondTorsionParameters, definedAtoms.size());
}

std::vector<BendBendPotential> Component::readBendBendPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<BendBendPotential, 4>(
      parsed_data, "BendBends", BendBendPotential::definitionForString, BendBendPotential::numberOfBendBendParameters,
      definedAtoms.size());
}

std::vector<BendTorsionPotential> Component::readBendTorsionPotentials(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  return readExplicitInternalPotentials<BendTorsionPotential, 4>(
      parsed_data, "BendTorsions", BendTorsionPotential::definitionForString,
      BendTorsionPotential::numberOfBendTorsionParameters, definedAtoms.size());
}

void Component::readCMAPPotentials(const ForceField &forceField,
                                   const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  intraMolecularPotentials.cmapMaps.clear();
  intraMolecularPotentials.cmaps.clear();

  // the maps of the component, then those of the force field (a component map shadows a force-field map)
  std::vector<CMAPMap> maps{};
  if (parsed_data.contains("CMAPs"))
  {
    for (auto &[_, item] : parsed_data["CMAPs"].items())
    {
      try
      {
        if (!item.is_object() || !item.contains("Name") || !item.contains("Resolution") || !item.contains("Energies"))
        {
          throw std::runtime_error("a CMAP map is an object with 'Name', 'Resolution' and 'Energies'");
        }
        std::vector<double> energies = item["Energies"].get<std::vector<double>>();
        for (double &energy : energies) energy *= Units::KelvinToEnergy;
        maps.emplace_back(item["Name"].get<std::string>(), item["Resolution"].get<std::size_t>(),
                          std::move(energies));
      }
      catch (std::exception const &e)
      {
        throw std::runtime_error(std::format("[Component reader]: error in CMAP map: {}\n", e.what()));
      }
    }
  }
  for (const CMAPMap &map : forceField.cmapMaps)
  {
    if (std::ranges::find(maps, map.name, &CMAPMap::name) == maps.end()) maps.push_back(map);
  }

  if (!parsed_data.contains("CMAPTorsions")) return;

  // only the maps in use are kept
  for (auto &[_, item] : parsed_data["CMAPTorsions"].items())
  {
    try
    {
      if (!item.is_array() || item.size() != 2 || !item[0].is_array())
      {
        throw std::runtime_error("a CMAP term is [[A, B, C, D, E], \"MapName\"]");
      }
      const std::vector<std::size_t> identifiers = item[0].get<std::vector<std::size_t>>();
      if (identifiers.size() != 5)
      {
        throw std::runtime_error(std::format("expected 5 identifiers, got {}", identifiers.size()));
      }
      for (std::size_t atom : identifiers)
      {
        if (atom >= definedAtoms.size())
        {
          throw std::runtime_error(std::format("atom index {} out of range ({} atoms)", atom, definedAtoms.size()));
        }
      }
      std::string mapName{};
      if (item[1].is_string())
      {
        mapName = item[1].get<std::string>();
      }
      else if (item[1].is_number_unsigned())
      {
        const std::size_t index = item[1].get<std::size_t>();
        if (index >= maps.size()) throw std::runtime_error(std::format("map index {} out of range", index));
        mapName = maps[index].name;
      }
      else
      {
        throw std::runtime_error("the map must be given by name (string) or index");
      }
      auto source = std::ranges::find(maps, mapName, &CMAPMap::name);
      if (source == maps.end()) throw std::runtime_error(std::format("unknown CMAP map '{}'", mapName));
      if (std::ranges::find(intraMolecularPotentials.cmapMaps, mapName, &CMAPMap::name) ==
          intraMolecularPotentials.cmapMaps.end())
      {
        intraMolecularPotentials.cmapMaps.push_back(*source);
      }
      intraMolecularPotentials.addCMAP(
          {identifiers[0], identifiers[1], identifiers[2], identifiers[3], identifiers[4]}, mapName);
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(std::format("Error in CMAPTorsions ({}): {}\n", item.dump(), e.what()));
    }
  }
}

double Component::readIntra14Scaling(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data,
                                     std::string_view key)
{
  const std::string name{key};
  if (!parsed_data.contains(name)) return 0.0;
  if (!parsed_data[name].is_number())
  {
    throw std::runtime_error(std::format("[Component reader]: '{}' must be a number\n", key));
  }
  const double scaling = parsed_data[name].get<double>();
  if (scaling < 0.0)
  {
    throw std::runtime_error(std::format("[Component reader]: '{}' must be non-negative\n", key));
  }
  return scaling;
}

namespace
{
// the scaling of a non-excluded pair while the scaled pairs of a component are collected
struct PairScaling
{
  double vdw{1.0}, coulomb{1.0};
  bool pair14{false};
};
}  // namespace

void Component::buildIntraMolecularNonBondedPairs(const ForceField &forceField)
{
  const std::size_t numberOfAtoms = atoms.size();

  IntraMolecularExclusions &exclusions = intraMolecularPotentials.exclusions;
  Potentials::ImplicitPairParameters &implicit = intraMolecularPotentials.implicitParameters;

  // Explicit pair terms (programmatic components) are scaling overrides of their pairs; a component keeps no
  // explicit pair terms.
  std::map<std::array<std::size_t, 2>, double> listedVanDerWaals{};
  for (const VanDerWaalsPotential &pair : intraMolecularPotentials.vanDerWaals)
  {
    listedVanDerWaals[{std::min(pair.identifiers[0], pair.identifiers[1]),
                       std::max(pair.identifiers[0], pair.identifiers[1])}] = pair.scaling;
  }
  std::map<std::array<std::size_t, 2>, double> listedCoulombs{};
  for (const CoulombPotential &pair : intraMolecularPotentials.coulombs)
  {
    listedCoulombs[{std::min(pair.identifiers[0], pair.identifiers[1]),
                    std::max(pair.identifiers[0], pair.identifiers[1])}] = pair.scaling;
  }
  intraMolecularPotentials.vanDerWaals.clear();
  intraMolecularPotentials.coulombs.clear();

  if (rigid || numberOfAtoms < 2)
  {
    exclusions = IntraMolecularExclusions::allPairs(numberOfAtoms);
    implicit = Potentials::ImplicitPairParameters{};
    return;
  }

  // The excluded pairs: 1-2, 1-3 and the pairs inside one rigid fragment (fixed separation).
  std::vector<std::array<std::size_t, 2>> excluded =
      connectivityTable.numberOfBeads == numberOfAtoms ? IntraMolecularExclusions::topologicalPairs(connectivityTable)
                                                       : std::vector<std::array<std::size_t, 2>>{};
  for (const Fragment &fragment : fragmentGraph.fragments)
  {
    if (!fragment.isRigidBody()) continue;
    for (std::size_t a = 0; a < fragment.atoms.size(); ++a)
    {
      for (std::size_t b = a + 1; b < fragment.atoms.size(); ++b)
      {
        excluded.push_back({std::min(fragment.atoms[a], fragment.atoms[b]), std::max(fragment.atoms[a], fragment.atoms[b])});
      }
    }
  }
  exclusions = IntraMolecularExclusions::fromPairs(numberOfAtoms, std::move(excluded));

  // The scaled pairs: the 1-4 pairs with the component's 1-4 scalings and the overrides, when not (1, 1).
  std::vector<std::array<std::size_t, 2>> pairs14 = connectivityTable.numberOfBeads == numberOfAtoms
                                                        ? IntraMolecularExclusions::pairs14(connectivityTable)
                                                        : std::vector<std::array<std::size_t, 2>>{};
  // A 1-4 pair of a force field with separate 1-4 pair parameters is kept apart from the generic pair loops even
  // at scaling (1, 1): its van der Waals interaction uses the 1-4 table.
  const bool pair14Parameters = forceField.hasPair14Parameters();
  std::map<std::array<std::size_t, 2>, PairScaling> scaling{};
  for (const std::array<std::size_t, 2> &pair : pairs14)
  {
    scaling[pair] = {intra14VanDerWaalsScaling, intra14ChargeChargeScaling, pair14Parameters};
  }
  for (const auto &[pair, value] : listedVanDerWaals)
  {
    scaling.try_emplace(pair, PairScaling{}).first->second.vdw = value;
  }
  for (const auto &[pair, value] : listedCoulombs)
  {
    scaling.try_emplace(pair, PairScaling{}).first->second.coulomb = value;
  }
  std::vector<IntraMolecularExclusions::ScaledPair> scaledPairs{};
  for (const auto &[pair, value] : scaling)
  {
    if (pair[0] >= numberOfAtoms || pair[1] >= numberOfAtoms || exclusions.isExcluded(pair[0], pair[1])) continue;
    const double scalingVDW = value.vdw;
    const double scalingCoulomb = forceField.useCharge ? value.coulomb : 1.0;
    if (scalingVDW == 1.0 && scalingCoulomb == 1.0 && !value.pair14) continue;
    scaledPairs.push_back({static_cast<std::uint32_t>(pair[0]), static_cast<std::uint32_t>(pair[1]), scalingVDW,
                           scalingCoulomb, value.pair14});
  }
  exclusions.setScaledPairs(std::move(scaledPairs));

  // The parameters to materialise the implicit pairs (CBMC growth plans): the force-field pair potential per pair
  // of atom types of the molecule and the charges. The energies use the force field.
  std::vector<std::size_t> types{};
  for (const Atom &atom : atoms) types.push_back(static_cast<std::size_t>(atom.type));
  std::ranges::sort(types);
  const auto duplicateTypes = std::ranges::unique(types);
  types.erase(duplicateTypes.begin(), duplicateTypes.end());
  implicit = Potentials::ImplicitPairParameters{};
  implicit.numberOfTypes = types.size();
  implicit.useCharge = forceField.useCharge;
  implicit.typeIndex.reserve(numberOfAtoms);
  implicit.charge.reserve(numberOfAtoms);
  for (const Atom &atom : atoms)
  {
    implicit.typeIndex.push_back(static_cast<std::uint32_t>(
        std::ranges::lower_bound(types, static_cast<std::size_t>(atom.type)) - types.begin()));
    implicit.charge.push_back(atom.charge);
  }
  implicit.parameters.resize(types.size() * types.size());
  implicit.parameters14.resize(types.size() * types.size());
  for (std::size_t a = 0; a < types.size(); ++a)
  {
    for (std::size_t b = 0; b < types.size(); ++b)
    {
      implicit.parameters[a * types.size() + b] = forceField(types[a], types[b]);
      implicit.parameters14[a * types.size() + b] = forceField.pair14(types[a], types[b]);
    }
  }
}

std::vector<std::vector<std::size_t>> Component::readRepeatUnits(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  if (!parsed_data.contains("RepeatUnits")) return {};

  std::vector<std::vector<std::size_t>> units{};
  try
  {
    units = parsed_data["RepeatUnits"].get<std::vector<std::vector<std::size_t>>>();
  }
  catch (std::exception const &e)
  {
    throw std::runtime_error(
        std::format("[Component reader]: 'RepeatUnits' must be an array of atom-index lists: {}\n", e.what()));
  }

  const std::size_t numberOfBeads = definedAtoms.size();
  const std::size_t numberOfUnits = units.size();
  if (numberOfUnits < 2)
  {
    throw std::runtime_error(std::format("[Component reader]: 'RepeatUnits' needs at least two repeat units\n"));
  }
  const std::size_t unitSize = units.front().size();
  if (unitSize == 0)
  {
    throw std::runtime_error(std::format("[Component reader]: 'RepeatUnits' entries must not be empty\n"));
  }

  // The units must form an ordered partition of the atoms into equally sized blocks.
  std::vector<std::size_t> unitOf(numberOfBeads, 0);
  std::vector<std::size_t> offsetOf(numberOfBeads, 0);
  std::vector<bool> seen(numberOfBeads, false);
  for (std::size_t k = 0; k != numberOfUnits; ++k)
  {
    if (units[k].size() != unitSize)
    {
      throw std::runtime_error(std::format("[Component reader]: all 'RepeatUnits' must have the same size\n"));
    }
    for (std::size_t j = 0; j != unitSize; ++j)
    {
      std::size_t atom = units[k][j];
      if (atom >= numberOfBeads || seen[atom])
      {
        throw std::runtime_error(
            std::format("[Component reader]: 'RepeatUnits' must partition the atom indices (atom {} invalid or "
                        "listed twice)\n",
                        atom));
      }
      seen[atom] = true;
      unitOf[atom] = k;
      offsetOf[atom] = j;
    }
  }
  if (numberOfUnits * unitSize != numberOfBeads)
  {
    throw std::runtime_error(std::format("[Component reader]: 'RepeatUnits' must cover every atom of the molecule\n"));
  }

  // Shift periodicity of the chemistry: atom j of every unit must have the same pseudo-atom type
  // and charge. Reptation relabels physical unit k+1 into the slots of unit k, so a chain with
  // distinct end groups (caps, initiator fragments) is chemically not shift-periodic and cannot
  // reptate by relabeling.
  for (std::size_t k = 1; k != numberOfUnits; ++k)
  {
    for (std::size_t j = 0; j != unitSize; ++j)
    {
      const Atom &current = definedAtoms[units[k][j]].first;
      const Atom &previous = definedAtoms[units[k - 1][j]].first;
      if (current.type != previous.type || current.charge != previous.charge)
      {
        throw std::runtime_error(
            std::format("[Component reader]: 'RepeatUnits' are not shift-periodic: atom {} of unit {} differs in "
                        "type or charge from atom {} of unit {}\n",
                        units[k][j], k, units[k - 1][j], k - 1));
      }
    }
  }

  auto shiftDown = [&](std::size_t atom) -> std::size_t { return units[unitOf[atom] - 1][offsetOf[atom]]; };

  // Canonical form of an identifier tuple: a term and its reverse describe the same interaction.
  auto normalized = [](std::vector<std::size_t> ids) -> std::vector<std::size_t>
  {
    std::vector<std::size_t> reversed(ids.rbegin(), ids.rend());
    return std::min(ids, reversed);
  };

  // Shift periodicity of the topology: the set of terms living entirely in units 0..M-2 must equal
  // the set of terms in units 1..M-1 shifted down by one unit. This single set equality covers the
  // interior periodicity and the equality of the head and tail connections at once. (Potential
  // parameters are generated from pseudo-atom type patterns, so identical types plus identical
  // index topology imply identical parameters.)
  // 'reversible': a term and its reverse are the same term (bonds, bends, torsions); the others are read
  // in their declared order. Entries of an identifier list beyond the atoms (a handedness) shift along.
  auto checkPeriodicTerms = [&](const auto& identifierLists, std::string_view name, bool reversible,
                                std::size_t numberOfAtomEntries = std::numeric_limits<std::size_t>::max())
  {
    std::set<std::vector<std::size_t>> lowTerms;
    std::set<std::vector<std::size_t>> shiftedTerms;
    for (const auto &identifiers : identifierLists)
    {
      std::vector<std::size_t> ids(identifiers.begin(), identifiers.end());
      const std::size_t atomEntries = std::min(ids.size(), numberOfAtomEntries);
      const std::span<const std::size_t> atoms(ids.data(), atomEntries);
      if (std::ranges::all_of(atoms, [&](std::size_t atom) { return unitOf[atom] <= numberOfUnits - 2; }))
      {
        lowTerms.insert(reversible ? normalized(ids) : ids);
      }
      if (std::ranges::all_of(atoms, [&](std::size_t atom) { return unitOf[atom] >= 1; }))
      {
        std::vector<std::size_t> shifted = ids;
        std::transform(atoms.begin(), atoms.end(), shifted.begin(), shiftDown);
        shiftedTerms.insert(reversible ? normalized(shifted) : shifted);
      }
    }
    if (lowTerms != shiftedTerms)
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'RepeatUnits' are not shift-periodic: the {} terms do not map onto themselves "
          "under the one-unit shift\n",
          name));
    }
  };

  checkPeriodicTerms(connectivityTable.findAllBonds(), "connectivity", true);
  checkPeriodicTerms(
      intraMolecularPotentials.bonds | std::views::transform([](const BondPotential& p) { return p.identifiers; }),
      "bond", true);
  checkPeriodicTerms(intraMolecularPotentials.ureyBradleys |
                         std::views::transform([](const UreyBradleyPotential& p) { return p.identifiers; }),
                     "Urey-Bradley", true);
  checkPeriodicTerms(
      intraMolecularPotentials.bends | std::views::transform([](const BendPotential& p) { return p.identifiers; }),
      "bend", true);
  checkPeriodicTerms(intraMolecularPotentials.inversionBends |
                         std::views::transform([](const InversionBendPotential& p) { return p.identifiers; }),
                     "inversion-bend", false);
  checkPeriodicTerms(intraMolecularPotentials.outOfPlaneBends |
                         std::views::transform([](const OutOfPlaneBendPotential& p) { return p.identifiers; }),
                     "out-of-plane-bend", false);
  checkPeriodicTerms(intraMolecularPotentials.torsions |
                         std::views::transform([](const TorsionPotential& p) { return p.identifiers; }),
                     "torsion", true);
  checkPeriodicTerms(intraMolecularPotentials.improperTorsions |
                         std::views::transform([](const TorsionPotential& p) { return p.identifiers; }),
                     "improper-torsion", false);
  checkPeriodicTerms(
      intraMolecularPotentials.cmaps | std::views::transform([](const CMAPPotential& p) { return p.identifiers; }),
      "CMAP", false);
  // a stereocentre shifts with its handedness: a syndiotactic chain is not shift-periodic
  checkPeriodicTerms(intraMolecularPotentials.chiralCenters | std::views::transform(
                                                                  [](const ChiralCenter& c)
                                                                  {
                                                                    return std::array<std::size_t, 5>{
                                                                        c.ids[0], c.ids[1], c.ids[2], c.ids[3],
                                                                        static_cast<std::size_t>(c.type)};
                                                                  }),
                     "chiral-centre", false, 4);
  // the cross terms and the explicit pair terms were not checked: a cross term present in one unit only was accepted
  checkPeriodicTerms(intraMolecularPotentials.bondBonds |
                         std::views::transform([](const BondBondPotential& p) { return p.identifiers; }),
                     "bond-bond", true);
  checkPeriodicTerms(intraMolecularPotentials.bondBends |
                         std::views::transform([](const BondBendPotential& p) { return p.identifiers; }),
                     "bond-bend", true);
  checkPeriodicTerms(intraMolecularPotentials.bondTorsions |
                         std::views::transform([](const BondTorsionPotential& p) { return p.identifiers; }),
                     "bond-torsion", true);
  checkPeriodicTerms(intraMolecularPotentials.bendBends |
                         std::views::transform([](const BendBendPotential& p) { return p.identifiers; }),
                     "bend-bend", true);
  checkPeriodicTerms(intraMolecularPotentials.bendTorsions |
                         std::views::transform([](const BendTorsionPotential& p) { return p.identifiers; }),
                     "bend-torsion", true);
  checkPeriodicTerms(intraMolecularPotentials.vanDerWaals |
                         std::views::transform([](const VanDerWaalsPotential& p) { return p.identifiers; }),
                     "Van der Waals pair", true);
  checkPeriodicTerms(intraMolecularPotentials.coulombs |
                         std::views::transform([](const CoulombPotential& p) { return p.identifiers; }),
                     "Coulomb pair", true);
  // (the excluded pairs follow from the connectivity and the rigid fragments, checked above and below)

  // The terms that map onto each other under the shift carry the same potential. A term is given by a pattern of
  // pseudo-atom types or by the indices of its atoms, and by index one unit can be given another force constant
  // or another functional form than the next: the move relabels the chain by one unit and takes the bonded
  // energy among the surviving units as unchanged, so the running energy drifted and the acceptance was that of
  // another molecule. 'symmetric': the parameters do not depend on the order the atoms are named in; for the
  // others a term named in the opposite order to its shifted counterpart is left to the reader of the terms.
  auto checkPeriodicParameters = [&](const auto& potentials, std::string_view name, bool symmetric, auto&& signature)
  {
    // every term of a tuple of atoms (several harmonics of one torsion are several terms of the same atoms), each
    // with the order its atoms are named in: the parameters of a term that is not symmetric belong to that order
    // (r_ab and r_bc of a bond-bend change places under the reverse)
    using Entry = std::pair<std::vector<double>, bool>;
    std::map<std::vector<std::size_t>, std::vector<Entry>> lowTerms;
    std::map<std::vector<std::size_t>, std::vector<Entry>> shiftedTerms;
    for (const auto& potential : potentials)
    {
      const std::vector<std::size_t> ids(potential.identifiers.begin(), potential.identifiers.end());
      const std::vector<double> parameters = signature(potential);
      if (std::ranges::all_of(ids, [&](std::size_t atom) { return unitOf[atom] <= numberOfUnits - 2; }))
      {
        const std::vector<std::size_t> key = normalized(ids);
        lowTerms[key].push_back({parameters, !symmetric && key != ids});
      }
      if (std::ranges::all_of(ids, [&](std::size_t atom) { return unitOf[atom] >= 1; }))
      {
        std::vector<std::size_t> shifted = ids;
        std::transform(ids.begin(), ids.end(), shifted.begin(), shiftDown);
        const std::vector<std::size_t> key = normalized(shifted);
        shiftedTerms[key].push_back({parameters, !symmetric && key != shifted});
      }
    }
    for (auto& [key, low] : lowTerms)
    {
      const auto found = shiftedTerms.find(key);
      if (found == shiftedTerms.end()) continue;  // the topology itself was checked above
      std::ranges::sort(low);
      std::ranges::sort(found->second);
      if (low != found->second)
      {
        std::string atoms{};
        for (std::size_t atom : key) atoms += std::format(" {}", atom);
        throw std::runtime_error(std::format(
            "[Component reader]: 'RepeatUnits' are not shift-periodic: the {} term(s) of atoms{} have another type, "
            "other parameters, another number of terms{} than the same term(s) one unit on\n",
            name, atoms, symmetric ? "" : " or name their atoms in the other order"));
      }
    }
  };
  auto typeAndParameters = [](const auto& potential)
  {
    std::vector<double> result{static_cast<double>(std::to_underlying(potential.type))};
    result.insert(result.end(), potential.parameters.begin(), potential.parameters.end());
    return result;
  };
  checkPeriodicParameters(intraMolecularPotentials.bonds, "bond", true, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.ureyBradleys, "Urey-Bradley", true, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.bends, "bend", true, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.torsions, "torsion", true, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.inversionBends, "inversion-bend", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.improperTorsions, "improper-torsion", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.outOfPlaneBends, "out-of-plane-bend", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.cmaps, "CMAP", false,
                          [&](const CMAPPotential& potential)
                          {
                            // the map itself: two indices may name maps of the same energies
                            const CMAPMap& map = intraMolecularPotentials.cmapMaps[potential.mapIndex];
                            std::vector<double> result{static_cast<double>(map.resolution)};
                            result.insert(result.end(), map.energies.begin(), map.energies.end());
                            return result;
                          });
  checkPeriodicParameters(intraMolecularPotentials.bondBonds, "bond-bond", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.bondBends, "bond-bend", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.bondTorsions, "bond-torsion", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.bendBends, "bend-bend", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.bendTorsions, "bend-torsion", false, typeAndParameters);
  checkPeriodicParameters(intraMolecularPotentials.vanDerWaals, "Van der Waals pair", true,
                          [](const VanDerWaalsPotential& potential)
                          { return std::vector<double>{potential.scaling, potential.pair14 ? 1.0 : 0.0}; });
  checkPeriodicParameters(intraMolecularPotentials.coulombs, "Coulomb pair", true,
                          [](const CoulombPotential& potential)
                          {
                            return std::vector<double>{static_cast<double>(std::to_underlying(potential.type)),
                                                       potential.scaling};
                          });

  // Rigid fragments must lie inside a single repeat unit, map onto rigid fragments under the shift,
  // and be congruent to their shifted counterparts (the relabeled body must fit the slot's rigid
  // reference geometry exactly).
  for (const auto &fragment : fragmentGraph.fragments)
  {
    if (!fragment.isRigidBody()) continue;
    std::size_t unit = unitOf[fragment.atoms.front()];
    for (std::size_t atom : fragment.atoms)
    {
      if (unitOf[atom] != unit)
      {
        throw std::runtime_error(std::format(
            "[Component reader]: 'RepeatUnits' invalid: rigid fragment straddles two repeat units (atom {})\n",
            atom));
      }
    }
    if (unit == 0) continue;

    const auto &shiftedFragment = fragmentGraph.fragments[fragmentGraph.atomFragmentIds[shiftDown(fragment.atoms.front())]];
    std::set<std::size_t> shiftedAtoms{};
    for (std::size_t atom : fragment.atoms) shiftedAtoms.insert(shiftDown(atom));
    if (std::set<std::size_t>(shiftedFragment.atoms.begin(), shiftedFragment.atoms.end()) != shiftedAtoms)
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'RepeatUnits' are not shift-periodic: rigid fragments do not map onto each other\n"));
    }
    for (std::size_t a = 0; a != fragment.atoms.size(); ++a)
    {
      for (std::size_t b = a + 1; b != fragment.atoms.size(); ++b)
      {
        double distance =
            (definedAtoms[fragment.atoms[a]].first.position - definedAtoms[fragment.atoms[b]].first.position).length();
        double shiftedDistance = (definedAtoms[shiftDown(fragment.atoms[a])].first.position -
                                  definedAtoms[shiftDown(fragment.atoms[b])].first.position)
                                     .length();
        if (std::abs(distance - shiftedDistance) > 1e-6)
        {
          throw std::runtime_error(
              std::format("[Component reader]: 'RepeatUnits' are not shift-periodic: rigid fragment reference "
                          "geometries differ between units\n"));
        }
      }
    }
  }

  // The chain that remains after removing an end unit must be connected, so that the CBMC growth of
  // the arriving unit has a well-defined anchored plan.
  std::array<std::vector<std::size_t>, 2> endPlacedSets{};
  for (std::size_t end = 0; end != 2; ++end)
  {
    const std::vector<std::size_t> &endUnit = (end == 0) ? units.front() : units.back();
    std::vector<bool> inEndUnit(numberOfBeads, false);
    for (std::size_t atom : endUnit) inEndUnit[atom] = true;
    for (std::size_t atom = 0; atom != numberOfBeads; ++atom)
    {
      if (!inEndUnit[atom]) endPlacedSets[end].push_back(atom);
    }
    if (!connectivityTable.checkIsConnectedSubgraph(endPlacedSets[end]))
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'RepeatUnits' invalid: removing an end unit disconnects the molecule\n"));
    }
  }

  // Reptation pairs the Rosenbluth weight of a tail-plan growth against a head-plan retrace (and
  // vice versa). Flexible acyclic steps draw their trial conformations from the exact bonded-
  // Boltzmann base sampler, so that pairing satisfies detailed balance for ANY pair of plans: no
  // congruence between the two end plans is required. Rigid-body and ring-closure steps still use
  // approximate internal-MC samplers whose deviations depend on the step structure; those deviations
  // cancel only when grow and retrace share the plan, so repeat units whose end plans contain such
  // steps must have congruent head and tail plans (same step sequence: step kind, rigid-body flag,
  // number and types of grown beads, and per-step counts of the filtered potential terms).
  {
    const std::vector<CBMC::GrowStep> &headPlan = growthPlan(endPlacedSets[0]);
    const std::vector<CBMC::GrowStep> &tailPlan = growthPlan(endPlacedSets[1]);
    auto usesApproximateSampler = [](const CBMC::GrowStep &step)
    { return step.rigidBody || step.kind == CBMC::GrowStep::Kind::CloseRing; };
    bool needsCongruence = std::any_of(headPlan.begin(), headPlan.end(), usesApproximateSampler) ||
                           std::any_of(tailPlan.begin(), tailPlan.end(), usesApproximateSampler);
    if (needsCongruence)
    {
      auto stepSignature = [&](const CBMC::GrowStep &step)
      {
        std::vector<std::size_t> grownTypes{};
        for (std::size_t bead : step.nextBeads) grownTypes.push_back(definedAtoms[bead].first.type);
        std::sort(grownTypes.begin(), grownTypes.end());
        // The potentials of the step and the geometry of the grown beads about the hinge, not their counts alone:
        // the samplers of these steps draw from exp(-beta U_step) / Z_step without a weight, and Z_step of the
        // head plan cancels against that of the tail plan only when the two steps are the same step. (A rigid
        // ring that is hinged on another atom from each end, a substituent on one side, has the same atoms and
        // the same number of terms.)
        auto termSignatures = [&](const auto &terms)
        {
          std::vector<std::vector<double>> signatures{};
          for (const auto &term : terms) signatures.push_back(typeAndParameters(term));
          std::ranges::sort(signatures);
          return signatures;
        };
        std::vector<std::pair<std::size_t, long long>> hingeGeometry{};
        for (std::size_t bead : step.nextBeads)
        {
          const double distance =
              (definedAtoms[bead].first.position - definedAtoms[step.currentBead].first.position).length();
          hingeGeometry.push_back({definedAtoms[bead].first.type, std::llround(distance * 1.0e6)});
        }
        std::ranges::sort(hingeGeometry);
        if (!step.rigidBody) hingeGeometry.clear();
        return std::make_tuple(step.kind, step.rigidBody, grownTypes, step.intra.bonds.size(), step.intra.bends.size(),
                               step.intra.torsions.size(), step.intra.vanDerWaals.size(), step.intra.coulombs.size(),
                               termSignatures(step.intra.bonds), termSignatures(step.intra.bends),
                               termSignatures(step.intra.torsions), termSignatures(step.intra.improperTorsions),
                               hingeGeometry);
      };
      bool congruent = headPlan.size() == tailPlan.size();
      for (std::size_t i = 0; congruent && i != headPlan.size(); ++i)
      {
        congruent = stepSignature(headPlan[i]) == stepSignature(tailPlan[i]);
      }
      if (!congruent)
      {
        throw std::runtime_error(std::format(
            "[Component reader]: 'RepeatUnits' invalid for reptation: the repeat unit contains rigid-body or "
            "ring-closure growth steps and its head and tail growth plans are not congruent. Those steps use "
            "approximate internal-MC trial samplers whose deviations only cancel between grow and retrace on the "
            "same plan; pairing them across non-congruent plans (as reptation does) would bias the sampled "
            "intramolecular distributions\n"));
      }
    }
  }

  return units;
}

std::vector<std::size_t> Component::backboneAtoms() const
{
  if (!endToEndAtoms.has_value()) return {};
  return connectivityTable.shortestPath(endToEndAtoms.value()[0], endToEndAtoms.value()[1]);
}

std::optional<std::array<std::size_t, 2>> Component::determineEndToEndAtoms(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const
{
  const std::size_t numberOfBeads = definedAtoms.size();

  // Explicit specification always wins.
  if (parsed_data.contains("EndToEndAtoms"))
  {
    std::array<std::size_t, 2> pair{};
    try
    {
      pair = parsed_data["EndToEndAtoms"].get<std::array<std::size_t, 2>>();
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(
          std::format("[Component reader]: 'EndToEndAtoms' must be an array of two atom indices: {}\n", e.what()));
    }
    if (pair[0] >= numberOfBeads || pair[1] >= numberOfBeads || pair[0] == pair[1])
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'EndToEndAtoms' [{}, {}] must be two distinct atom indices below {}\n", pair[0],
          pair[1], numberOfBeads));
    }
    return pair;
  }

  if (numberOfBeads < 2) return std::nullopt;

  // A chain declared with 'RepeatUnits': the ends are the backbone entry bead of the first unit and
  // the backbone exit bead of the last unit. The units are shift-periodic, so the (unique up to
  // slots) bond crossing the first junction identifies both backbone slots: the slot bonding
  // FORWARD into the next unit (exit) and the slot receiving that bond (entry). This deliberately
  // skips side-chain atoms, which can form the longest graph path but are not the polymer ends.
  if (repeatUnits.size() >= 2)
  {
    const std::vector<std::size_t> &firstUnit = repeatUnits.front();
    const std::vector<std::size_t> &secondUnit = repeatUnits[1];
    for (std::size_t slotA = 0; slotA != firstUnit.size(); ++slotA)
    {
      for (std::size_t slotB = 0; slotB != secondUnit.size(); ++slotB)
      {
        if (connectivityTable[firstUnit[slotA], secondUnit[slotB]])
        {
          // slotA bonds forward (exit), slotB receives (entry).
          return std::array<std::size_t, 2>{firstUnit[slotB], repeatUnits.back()[slotA]};
        }
      }
    }
    // Validated repeat units are always connected; not reached.
  }

  // General molecule: the endpoints of the topological diameter of the bond graph (the two termini
  // of a linear chain; for branched molecules an explicit 'EndToEndAtoms' may be preferable).
  return connectivityTable.graphDiameterEndpoints();
}

std::vector<ReactiveSite> Component::readReactiveSites(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const
{
  std::vector<ReactiveSite> sites{};
  if (!parsed_data.contains("ReactiveSites")) return sites;

  const auto &list = parsed_data["ReactiveSites"];
  if (!list.is_array())
  {
    throw std::runtime_error(
        std::format("[Component reader]: 'ReactiveSites' must be an array, got {}\n", list.dump()));
  }

  for (const auto &item : list)
  {
    ReactiveSite site{};
    try
    {
      if (item.is_array())
      {
        if (item.size() < 2 || item.size() > 3)
        {
          throw std::runtime_error("expected [atom, \"type\"] or [atom, \"type\", valence]");
        }
        site.atom = item[0].get<std::size_t>();
        site.siteType = item[1].get<std::string>();
        if (item.size() == 3) site.valence = item[2].get<std::size_t>();
      }
      else if (item.is_object())
      {
        site.atom = item.at("Atom").get<std::size_t>();
        site.siteType = item.at("Type").get<std::string>();
        if (item.contains("Valence")) site.valence = item["Valence"].get<std::size_t>();
        if (item.contains("LinkBend"))
        {
          const auto &bend = item["LinkBend"];
          if (!bend.is_array() || bend.size() != 2)
          {
            throw std::runtime_error("'LinkBend' must be [\"POTENTIAL\", [parameters...]]");
          }
          std::string bendName = bend[0].get<std::string>();
          std::ranges::transform(bendName, bendName.begin(), [](unsigned char c) { return std::toupper(c); });
          if (!BendPotential::definitionForString.contains(bendName))
          {
            throw std::runtime_error(std::format("unknown bend potential '{}'", bend[0].get<std::string>()));
          }
          // a FIXED or RIGID bend is a constraint without energy, which nothing holds across a link: it had no force
          // at all (as the polymer bends, which refuse it)
          const BendType linkType = BendPotential::definitionForString.at(bendName);
          if (linkType == BendType::Fixed || linkType == BendType::Rigid)
          {
            throw std::runtime_error(
                "'LinkBend' cannot be FIXED or RIGID (it would have no force); use a stiff "
                "HARMONIC bend");
          }
          site.linkBend = BendPotential({0, 1, 2}, linkType, bend[1].get<std::vector<double>>());
        }
      }
      else
      {
        throw std::runtime_error("expected an array or an object");
      }
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(
          std::format("[Component reader]: error in 'ReactiveSites' entry {}: {}\n", item.dump(), e.what()));
    }

    if (site.atom >= definedAtoms.size())
    {
      throw std::runtime_error(
          std::format("[Component reader]: 'ReactiveSites' entry {}: atom index {} out of range (molecule has {} "
                      "atoms)\n",
                      item.dump(), site.atom, definedAtoms.size()));
    }
    if (site.valence == 0)
    {
      throw std::runtime_error(
          std::format("[Component reader]: 'ReactiveSites' entry {}: the valence must be at least 1\n", item.dump()));
    }
    if (std::ranges::any_of(sites, [&](const ReactiveSite &other) { return other.atom == site.atom; }))
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'ReactiveSites' entry {}: atom {} is listed twice\n", item.dump(), site.atom));
    }
    sites.push_back(site);
  }
  return sites;
}

std::vector<ReactiveGroup> Component::readReactiveGroups(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const
{
  std::vector<ReactiveGroup> groups{};
  if (parsed_data.contains("PolymerizationSites"))
  {
    throw std::runtime_error(
        "[Component reader]: 'PolymerizationSites' is no longer read; declare the groups with 'ReactiveGroups' "
        "({\"Type\" : \"name\", \"State\" : \"monomer\", \"Atoms\" : {\"role\" : index, ...}}) and the "
        "chemistry with the 'Reactions' of the 'Polymerization' block\n");
  }
  if (!parsed_data.contains("ReactiveGroups")) return groups;

  const auto &list = parsed_data["ReactiveGroups"];
  if (!list.is_array())
  {
    throw std::runtime_error(
        std::format("[Component reader]: 'ReactiveGroups' must be an array of objects, got {}\n", list.dump()));
  }

  for (const auto &item : list)
  {
    ReactiveGroup group{};
    try
    {
      if (!item.is_object()) throw std::runtime_error("expected an object");
      group.type = item.at("Type").get<std::string>();
      if (item.contains("State")) group.initialState = item["State"].get<std::string>();
      const auto &roleAtoms = item.at("Atoms");
      if (!roleAtoms.is_object() || roleAtoms.empty()) throw std::runtime_error("'Atoms' must be a non-empty object {role : index}");
      for (const auto &[role, index] : roleAtoms.items())
      {
        if (!index.is_number_unsigned()) throw std::runtime_error(std::format("the atom of role '{}' must be an index", role));
        group.atoms.emplace_back(role, index.get<std::size_t>());
      }
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(
          std::format("[Component reader]: error in 'ReactiveGroups' entry {}: {}\n", item.dump(), e.what()));
    }

    if (group.type.empty() || group.initialState.empty())
    {
      throw std::runtime_error(std::format(
          "[Component reader]: 'ReactiveGroups' entry {}: 'Type' and 'State' must be non-empty names\n", item.dump()));
    }
    for (std::size_t i = 0; i < group.atoms.size(); ++i)
    {
      const auto &[role, atom] = group.atoms[i];
      if (atom >= definedAtoms.size())
      {
        throw std::runtime_error(std::format(
            "[Component reader]: 'ReactiveGroups' entry {}: atom index {} of role '{}' out of range (molecule has {} "
            "atoms)\n",
            item.dump(), atom, role, definedAtoms.size()));
      }
      for (std::size_t j = 0; j < i; ++j)
      {
        if (group.atoms[j].first == role)
        {
          throw std::runtime_error(std::format(
              "[Component reader]: 'ReactiveGroups' entry {}: the role '{}' is listed twice\n", item.dump(), role));
        }
        if (group.atoms[j].second == atom)
        {
          throw std::runtime_error(std::format(
              "[Component reader]: 'ReactiveGroups' entry {}: atom {} is listed twice\n", item.dump(), atom));
        }
      }
      if (std::ranges::any_of(groups, [&](const ReactiveGroup &other) { return other.contains(atom); }))
      {
        throw std::runtime_error(std::format(
            "[Component reader]: 'ReactiveGroups' entry {}: atom {} is shared with another group\n", item.dump(), atom));
      }
    }
    groups.push_back(std::move(group));
  }
  return groups;
}

std::vector<std::vector<std::size_t>> Component::readPartialReinsertionFixedAtoms(
    const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<std::vector<std::size_t>> config_moves{};

  if (parsed_data.contains("Partial-reinsertion"))
  {
    auto item = parsed_data["Partial-reinsertion"];
    if (!item.is_array())
    {
      throw std::runtime_error(std::format("[Component reader]: item {} must be an array\n", item.dump()));
    }

    try
    {
      config_moves = parsed_data["Partial-reinsertion"].get<std::vector<std::vector<std::size_t>>>();
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(std::format("Error in defined partial reinsertion ({}): {}\n", item.dump(), e.what()));
    }
  }

  // A fixed set need not be connected: fixed atoms on both sides of a regrown part make it a
  // fixed-endpoint regrowth (the interior segment is grown from one side and closed onto the other,
  // see cbmc_bridge_closure). It must be a proper, non-empty set of valid atoms that leaves something
  // to regrow; whether the regrown part can be grown (no rigid body or ring closed onto a second
  // fixed atom, no bead bonded to three fixed atoms) is decided when its growth plan is built below.
  for (const std::vector<std::size_t> &config_move : config_moves)
  {
    std::stringstream result{};
    std::copy(config_move.begin(), config_move.end(), std::ostream_iterator<std::size_t>(result, " "));

    if (config_move.empty())
    {
      throw std::runtime_error("Error in defined partial reinsertion (an empty fixed set)\n");
    }
    for (std::size_t atom : config_move)
    {
      if (atom >= connectivityTable.numberOfBeads)
      {
        throw std::runtime_error(std::format(
            "Error in defined partial reinsertion ({}): atom index {} out of range (molecule has {} atoms)\n",
            result.str(), atom, connectivityTable.numberOfBeads));
      }
    }
    if (std::set<std::size_t>(config_move.begin(), config_move.end()).size() != config_move.size())
    {
      throw std::runtime_error(
          std::format("Error in defined partial reinsertion ({}): an atom is listed twice\n", result.str()));
    }
    if (config_move.size() >= connectivityTable.numberOfBeads)
    {
      throw std::runtime_error(
          std::format("Error in defined partial reinsertion ({}): every atom is fixed, nothing to regrow\n",
                      result.str()));
    }
  }

  for (const std::vector<std::size_t> &config_move : config_moves)
  {
    std::vector<std::size_t> beads_already_placed = config_move;

    do
    {
      // The growth is fragment-aware: each rigid body is grown as a single unit and the flexible
      // beads follow the fragment-graph spanning tree, so a partial-reinsertion fixed set must allow
      // the growth to complete one fragment at a time.
      std::optional<std::vector<std::size_t>> nextBeads =
          fragmentGraph.nextGrowBeads(beads_already_placed, connectivityTable);
      if (nextBeads.has_value())
      {
        beads_already_placed.insert(beads_already_placed.end(), nextBeads->begin(), nextBeads->end());
      }
      else
      {
        std::stringstream result{};
        std::copy(config_move.begin(), config_move.end(),
                  std::ostream_iterator<std::size_t>(result, " "));

        throw std::runtime_error(
            std::format("Error in defined partial reinsertion\n"
                        "{} does not satisfy requirement that all branches need to be grown at the same time\n",
                        result.str()));
      }
    } while (beads_already_placed.size() < connectivityTable.numberOfBeads);
  }

  return config_moves;
}

std::vector<ChiralCenter> Component::readChiralCenters(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data)
{
  std::vector<ChiralCenter> chiral_centers{};

  if (!parsed_data.contains("ChiralCenters"))
  {
    return chiral_centers;
  }

  if (!parsed_data["ChiralCenters"].is_array())
  {
    throw std::runtime_error(
        std::format("[Component reader]: 'ChiralCenters' must be an array of atom-index quadruples\n"));
  }

  std::size_t numberOfBeads = definedAtoms.size();
  for (auto &[_, item] : parsed_data["ChiralCenters"].items())
  {
    std::array<std::size_t, 4> ids{};
    try
    {
      ids = item.get<std::array<std::size_t, 4>>();
    }
    catch (std::exception const &e)
    {
      throw std::runtime_error(std::format(
          "[Component reader]: each entry of 'ChiralCenters' must be an array of four atom indices "
          "[center, neighbor1, neighbor2, neighbor3] ({}): {}\n",
          item.dump(), e.what()));
    }

    for (std::size_t id : ids)
    {
      if (id >= numberOfBeads)
      {
        throw std::runtime_error(
            std::format("[Component reader]: chiral-center atom index {} out of range (molecule has {} atoms)\n", id,
                        numberOfBeads));
      }
    }
    std::array<std::size_t, 4> sorted = ids;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
    {
      throw std::runtime_error(std::format(
          "[Component reader]: the four atom indices of a chiral center must be distinct ({})\n", item.dump()));
    }

    // A centre is a tetrahedral atom with three of its bonded neighbours: the CBMC growth decides a centre's
    // parity at the step that places its neighbours around it, and the moves that rotate a part of the molecule
    // rigidly about a bond (the pivots) move such a centre as a whole or not at all. A quadruple that reaches
    // past the bonded neighbours would be enforced by neither.
    for (std::size_t k = 1; k != 4; ++k)
    {
      if (!connectivityTable[ids[0], ids[k]])
      {
        throw std::runtime_error(std::format(
            "[Component reader]: chiral center ({}): atom {} is not bonded to the center atom {}; a chiral center is "
            "a tetrahedral atom with three of its bonded neighbors\n",
            item.dump(), ids[k], ids[0]));
      }
    }

    // The handedness follows from the reference geometry: the signed volume of the tetrahedron
    // spanned by the three neighbors relative to the center. A (near-)planar center carries no
    // handedness and cannot be preserved during growth.
    double3 p0 = atoms[ids[0]].position;
    double3 d1 = atoms[ids[1]].position - p0;
    double3 d2 = atoms[ids[2]].position - p0;
    double3 d3 = atoms[ids[3]].position - p0;
    double signedVolume = double3::dot(d1, double3::cross(d2, d3));
    if (std::abs(signedVolume) < 1e-6)
    {
      throw std::runtime_error(std::format(
          "[Component reader]: chiral center ({}) is planar in the reference geometry, its parity is undefined\n",
          item.dump()));
    }

    ChiralCenter center{};
    center.type = signedVolume > 0.0 ? ChiralCenter::Chirality::R_Chiral : ChiralCenter::Chirality::S_Chiral;
    center.ids = ids;
    chiral_centers.push_back(center);
  }

  return chiral_centers;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const Component &c)
{
  archive << c.versionNumber;

  archive << c.type;

  archive << c.name;
  archive << c.filenameData;
  archive << c.filename;

  archive << c.blockingPockets;
  archive << c.automaticBlockingPockets;

  archive << c.rigid;
  archive << c.translationalDegreesOfFreedom;
  archive << c.rotationalDegreesOfFreedom;

  archive << c.criticalTemperature;
  archive << c.criticalPressure;
  archive << c.acentricFactor;
  archive << c.molFraction;
  archive << c.swappable;
  archive << c.partialPressure;

  archive << c.totalMass;
  archive << c.fugacityCoefficient;
  archive << c.fugacityCoefficientGiven;
  archive << c.chemicalPotential;
  archive << c.lnPartitionFunctionSpecies;
  archive << c.lnPartitionFunctionFromJANAF;
  archive << c.amountOfExcessMolecules;
  archive << c.bulkFluidDensity;
  archive << c.compressibility;

  archive << c.idealGasRosenbluthWeight;
  archive << c.idealGasEnergy;
  archive << c.crossSection;
  archive << c.liquidVolume;
  archive << c.saturationPressure;

  archive << c.netCharge;
  archive << c.startingBead;
  archive << c.pivotRandomizationFraction;
  archive << c.pivotCBMCNumberOfTrialAngles;
  archive << c.pivotCBMCRandomizationFraction;
  archive << c.numberOfTrialMolecules;
  archive << c.crankshaftRandomizationFraction;
  archive << c.crankshaftMaxSegmentSize;
  archive << c.concertedRotationRandomizationFraction;
  archive << c.beadFlipRandomizationFraction;
  archive << c.repeatUnits;
  archive << c.endToEndAtoms;
  archive << c.definedAtoms;

  archive << c.inertiaVector;
  archive << c.inverseInertiaVector;
  archive << c.shapeType;
  archive << c.atoms;

  archive << c.connectivityTable;
  archive << c.intraMolecularPotentials;
  archive << c.bondDipoles;
  archive << c.isolatedChargeFreeEnergy;
  archive << c.excessReferenceVolume;
  archive << c.intra14VanDerWaalsScaling;
  archive << c.intra14ChargeChargeScaling;
  archive << c.fragmentGraph;
  archive << c.partialReinsertionFixedAtoms;
  archive << c.identityChanges;
  archive << c.gibbsIdentityChanges;
  archive << c.identitySwitches;

  archive << c.initialNumberOfMolecules;

  archive << c.lambdaGC;
  archive << c.lambdaGibbs;
  archive << c.hasFractionalMolecule;
  archive << c.fixedLambdaBin;
  archive << c.fixedLambdaCoordinate;

  archive << c.mc_moves_probabilities;
  archive << c.mc_moves_statistics;
  archive << c.mc_moves_cputime;

  archive << c.cbmcMoveStatistics;

  archive << c.averageRosenbluthWeights;
  archive << c.averageGibbsRosenbluthWeights;

  archive << c.lnPartitionFunction;

  archive << c.pairComponentId;
  archive << c.maximumPairDistance;

  archive << c.groupComponentIds;
  archive << c.maximumGroupDistance;

  archive << c.tetheredProtonHopSiteGroups;

  archive << c.lambdaPairSwap;
  archive << c.lambdaPairSwapCB;

  archive << c.lambdaGroupSwap;
  archive << c.lambdaGroupSwapCB;

  archive << c.reactiveSites;
  archive << c.reactiveGroups;
  archive << c.pseudoAtomMasses;

  archive << c.moleculePropertiesSettings;
  archive << c.moleculeShapeSettings;
  archive << c.moleculeBackboneSettings;
  archive << c.endToEndACFSettings;

  archive << c.idealGasRosenbluthWeightLadder;
  archive << c.idealGasEnergyLadder;
  archive << c.logInsertionNormalization;

  archive << c.idealGasRosenbluthWeightEstimate.has_value();
  if (c.idealGasRosenbluthWeightEstimate.has_value())
  {
    archive << c.idealGasRosenbluthWeightEstimate->temperature;
    archive << c.idealGasRosenbluthWeightEstimate->logRosenbluthWeight;
    archive << c.idealGasRosenbluthWeightEstimate->relativeError;
    archive << c.idealGasRosenbluthWeightEstimate->numberOfGrows;
    archive << c.idealGasRosenbluthWeightEstimate->converged;
  }
  archive << c.idealGasRosenbluthWeightTolerance;
  archive << c.constraintTolerance;
  archive << c.constraintMaximumIterations;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, Component &c)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > c.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format(
        "Invalid version {} reading 'Component' (expected {}) at line {} in file {}\n", versionNumber,
        c.versionNumber, location.line(), location.file_name()));
  }

  archive >> c.type;

  archive >> c.name;
  archive >> c.filenameData;
  archive >> c.filename;

  archive >> c.blockingPockets;
  archive >> c.automaticBlockingPockets;

  archive >> c.rigid;
  archive >> c.translationalDegreesOfFreedom;
  archive >> c.rotationalDegreesOfFreedom;

  archive >> c.criticalTemperature;
  archive >> c.criticalPressure;
  archive >> c.acentricFactor;
  archive >> c.molFraction;
  archive >> c.swappable;
  archive >> c.partialPressure;

  archive >> c.totalMass;
  archive >> c.fugacityCoefficient;
  archive >> c.fugacityCoefficientGiven;
  archive >> c.chemicalPotential;
  archive >> c.lnPartitionFunctionSpecies;
  archive >> c.lnPartitionFunctionFromJANAF;
  archive >> c.amountOfExcessMolecules;
  archive >> c.bulkFluidDensity;
  archive >> c.compressibility;

  archive >> c.idealGasRosenbluthWeight;
  archive >> c.idealGasEnergy;
  archive >> c.crossSection;
  archive >> c.liquidVolume;
  archive >> c.saturationPressure;

  archive >> c.netCharge;
  archive >> c.startingBead;
  archive >> c.pivotRandomizationFraction;
  archive >> c.pivotCBMCNumberOfTrialAngles;
  archive >> c.pivotCBMCRandomizationFraction;
  archive >> c.numberOfTrialMolecules;
  archive >> c.crankshaftRandomizationFraction;
  archive >> c.crankshaftMaxSegmentSize;
  archive >> c.concertedRotationRandomizationFraction;
  archive >> c.beadFlipRandomizationFraction;
  archive >> c.repeatUnits;
  archive >> c.endToEndAtoms;
  archive >> c.definedAtoms;

  archive >> c.inertiaVector;
  archive >> c.inverseInertiaVector;
  archive >> c.shapeType;
  archive >> c.atoms;

  archive >> c.connectivityTable;
  archive >> c.intraMolecularPotentials;
  c.bondDipoles.clear();
  c.isolatedChargeFreeEnergy = 0.0;
  c.excessReferenceVolume = 0.0;
  // (version 1 is that of RASPA 3.1.0, version 2 that of the next release, whatever is added before it: a restart file
  // of a development version in between is not supported)
  if (versionNumber >= 2)
  {
    archive >> c.bondDipoles;
    archive >> c.isolatedChargeFreeEnergy;
    archive >> c.excessReferenceVolume;
    for (const auto& bond : c.bondDipoles)
      if (!bond.validFor(c.definedAtoms.size())) throw std::runtime_error("Invalid component BondDipoles in restart");
  }
  archive >> c.intra14VanDerWaalsScaling;
  archive >> c.intra14ChargeChargeScaling;
  archive >> c.fragmentGraph;
  archive >> c.partialReinsertionFixedAtoms;
  archive >> c.identityChanges;
  archive >> c.gibbsIdentityChanges;
  archive >> c.identitySwitches;

  archive >> c.initialNumberOfMolecules;

  archive >> c.lambdaGC;
  archive >> c.lambdaGibbs;
  archive >> c.hasFractionalMolecule;
  archive >> c.fixedLambdaBin;
  archive >> c.fixedLambdaCoordinate;

  archive >> c.mc_moves_probabilities;
  archive >> c.mc_moves_statistics;
  archive >> c.mc_moves_cputime;

  archive >> c.cbmcMoveStatistics;

  archive >> c.averageRosenbluthWeights;
  archive >> c.averageGibbsRosenbluthWeights;

  archive >> c.lnPartitionFunction;

  archive >> c.pairComponentId;
  archive >> c.maximumPairDistance;

  archive >> c.groupComponentIds;
  archive >> c.maximumGroupDistance;

  archive >> c.tetheredProtonHopSiteGroups;

  archive >> c.lambdaPairSwap;
  archive >> c.lambdaPairSwapCB;

  archive >> c.lambdaGroupSwap;
  archive >> c.lambdaGroupSwapCB;

  archive >> c.reactiveSites;
  archive >> c.reactiveGroups;
  archive >> c.pseudoAtomMasses;

  archive >> c.moleculePropertiesSettings;
  archive >> c.moleculeShapeSettings;
  archive >> c.moleculeBackboneSettings;
  archive >> c.endToEndACFSettings;

  archive >> c.idealGasRosenbluthWeightLadder;
  archive >> c.idealGasEnergyLadder;
  archive >> c.logInsertionNormalization;

  c.idealGasRosenbluthWeightEstimate.reset();
  bool hasEstimate{false};
  archive >> hasEstimate;
  if (hasEstimate)
  {
    Component::IdealGasRosenbluthWeightEstimate estimate{};
    archive >> estimate.temperature;
    archive >> estimate.logRosenbluthWeight;
    archive >> estimate.relativeError;
    archive >> estimate.numberOfGrows;
    archive >> estimate.converged;
    c.idealGasRosenbluthWeightEstimate = estimate;
  }
  archive >> c.idealGasRosenbluthWeightTolerance;
  archive >> c.constraintTolerance;
  archive >> c.constraintMaximumIterations;

  // the constraints follow from the potentials and the fragments
  c.buildDistanceConstraints();

  // The derived data of the topology, never serialized: a component read into one that was in use (not a fresh one)
  // kept the plans, guides and move topologies of the molecule it held before
  c.growthPlanCache.clear();
  c.growthPlanBeta.reset();
  // (and the conformations grown or equilibrated for it: those of another species of as many atoms were reused,
  // with its types and charges)
  c.grownIdealGasAtoms.clear();
  c.conformationReservoir.clear();
  c.recoilReferenceConformations.clear();
  c.recoilGrowthStatistics = {};
  c.baseCouplingConstantsMemo.clear();
  c.closureGuideMemo.clear();
  c.lookaheadGuideMemo.clear();
  c.recoilReferenceStepEnergiesCache.clear();
  c.pivotBondsCache.reset();
  c.crankshaftUnitsCache.reset();
  c.concertedRotationWindowsCache.reset();
  c.bridgingTopologyCache.reset();
  c.displaceableBeadsCache.reset();
  c.flipBeadsCache.reset();

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("Component: Error in binary restart\n"));
  }
#endif

  return archive;
}

std::string Component::repr() const { return std::string("Component test"); }

Component Component::makeMethane(const ForceField &forceField, std::size_t id)
{
  std::optional<std::size_t> type_ch4 = forceField.findPseudoAtom("CH4");
  if (!type_ch4.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "CH4"));
  }

  return Component(forceField, "methane", 190.564, 4599200, 0.01142, 
                   {Atom({0, 0, 0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(type_ch4.value()), static_cast<std::uint8_t>(id), false, false)},
                   {}, {}, 5, 21);
}

Component Component::makeCO2(const ForceField &forceField, std::size_t id, bool useCharges)
{
  const double qC = useCharges ? 0.6512 : 0.0;
  const double qO = useCharges ? -0.3256 : 0.0;

  std::optional<std::size_t> type_c_co2 = forceField.findPseudoAtom("C_co2");
  if (!type_c_co2.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "C_co2"));
  }

  std::optional<std::size_t> type_o_co2 = forceField.findPseudoAtom("O_co2");
  if (!type_o_co2.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "O_co2"));
  }

  return Component(
      forceField, "CO2", 304.1282, 7377300.0, 0.22394,
      {Atom({0, 0,  1.149},  qO, 1.0, 0, static_cast<std::uint16_t>(type_o_co2.value()), static_cast<std::uint8_t>(id), false, false), 
       Atom({0, 0,  0.000},  qC, 1.0, 0, static_cast<std::uint16_t>(type_c_co2.value()), static_cast<std::uint8_t>(id), false, false),
       Atom({0, 0, -1.149},  qO, 1.0, 0, static_cast<std::uint16_t>(type_o_co2.value()), static_cast<std::uint8_t>(id), false, false)},
      {}, {}, 5, 21);
}

Component Component::makeN2(const ForceField &forceField, std::size_t id, bool useCharges)
{
  std::optional<std::size_t> type_n_n2 = forceField.findPseudoAtom("N_n2");
  if (!type_n_n2.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "N_n2"));
  }

  std::optional<std::size_t> type_n_com = forceField.findPseudoAtom("N_com");
  if (!type_n_com.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "N_com"));
  }

  const double qN = useCharges ? forceField.pseudoAtoms[type_n_n2.value()].charge : 0.0;
  const double qCom = useCharges ? forceField.pseudoAtoms[type_n_com.value()].charge : 0.0;

  Component component(
      forceField, "N2", 126.192, 3395800.0, 0.0372,
      {Atom({0, 0,  0.55}, qN, 1.0, 0, static_cast<std::uint16_t>(type_n_n2.value()), static_cast<std::uint8_t>(id), false, false),
       Atom({0, 0,  0.00}, qCom, 1.0, 0, static_cast<std::uint16_t>(type_n_com.value()), static_cast<std::uint8_t>(id), false, false),
       Atom({0, 0, -0.55}, qN, 1.0, 0, static_cast<std::uint16_t>(type_n_n2.value()), static_cast<std::uint8_t>(id), false, false)},
      {}, {}, 5, 21);
  component.crossSection = 16.2;
  component.liquidVolume = 57.7;
  component.saturationPressure = 101325.0;
  return component;
}

Component Component::makeSphericalProbe(const ForceField &forceField, std::size_t id, std::string_view typeName)
{
  const std::string name(typeName);
  std::optional<std::size_t> type = forceField.findPseudoAtom(name);
  if (!type.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", name));
  }

  Component component(
      forceField, name, 126.192, 3395800.0, 0.0372,
      {Atom({0, 0, 0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(type.value()), static_cast<std::uint8_t>(id), false,
            false)},
      {}, {}, 5, 21);
  if (!(component.totalMass > 0.0))
  {
    component.totalMass = 28.0134;
    if (!component.definedAtoms.empty()) component.definedAtoms.front().second = 28.0134;
    // atomMass() reads the per-type table first: without this the massless probe type still gave zero there
    if (type.value() < component.pseudoAtomMasses.size()) component.pseudoAtomMasses[type.value()] = 28.0134;
  }
  return component;
}

Component Component::makeWater(const ForceField &forceField, std::size_t id, bool useCharges)
{
  const double qh = useCharges ? 0.241 : 0.0;
  const double ql = useCharges ? -0.241 : 0.0;

  std::optional<std::size_t> type_ow = forceField.findPseudoAtom("Ow");
  if (!type_ow.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "Ow"));
  }

  std::optional<std::size_t> type_hw = forceField.findPseudoAtom("Hw");
  if (!type_hw.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "Hw"));
  }

  std::optional<std::size_t> type_lw = forceField.findPseudoAtom("Lw");
  if (!type_lw.has_value())
  {
    throw std::runtime_error(
        std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", "Lw"));
  }

  return Component(
      forceField, "water", 0.0, 0.0, 0.0,
      {Atom(double3(0.0, 0.0, 0.0), 0.0, 1.0, 0, static_cast<std::uint16_t>(type_ow.value()), static_cast<std::uint8_t>(id), false, false),
       Atom(double3(-0.75695032726366118157, 0.0, -0.58588227661829499395), qh, 1.0, 0, static_cast<std::uint16_t>(type_hw.value()), static_cast<std::uint8_t>(id), false, false),
       Atom(double3(0.75695032726366118157, 0.0, -0.58588227661829499395), qh, 1.0, 0, static_cast<std::uint16_t>(type_hw.value()), static_cast<std::uint8_t>(id), false, false),
       Atom(double3(0.0, -0.57154330164408200866, 0.40415127656087122858), ql, 1.0, 0, static_cast<std::uint16_t>(type_lw.value()), static_cast<std::uint8_t>(id), false, false),
       Atom(double3(0.0, 0.57154330164408200866, 0.40415127656087122858), ql, 1.0, 0, static_cast<std::uint16_t>(type_lw.value()), static_cast<std::uint8_t>(id), false, false)},
      {}, {}, 5, 21);
}

Component Component::makeIon(const ForceField &forceField, std::size_t id, std::string_view name, std::size_t type, double q)
{
  return Component(forceField, std::string{name}, 0.0, 0.0, 0.0,
                   {Atom({0, 0, 0}, q, 1.0, 0, static_cast<std::uint16_t>(type), static_cast<std::uint8_t>(id), false, false)}, {},
                   {}, 5, 21);
}

void Component::setNumberOfBlocks(std::size_t blocks)
{
  if (blocks == numberOfBlocks() && averageRosenbluthWeights.numberOfBlocks == blocks &&
      averageGibbsRosenbluthWeights.numberOfBlocks == blocks)
  {
    return;
  }

  lambdaGC.setNumberOfBlocks(blocks);
  lambdaGibbs.setNumberOfBlocks(blocks);
  lambdaPairSwap.setNumberOfBlocks(blocks);
  lambdaPairSwapCB.setNumberOfBlocks(blocks);
  lambdaGroupSwap.setNumberOfBlocks(blocks);
  lambdaGroupSwapCB.setNumberOfBlocks(blocks);
  averageRosenbluthWeights = PropertyWidom(blocks);
  averageGibbsRosenbluthWeights = PropertyGibbsWidom(blocks);
}

std::vector<std::optional<std::size_t>> Component::pairSwapDriverOf(std::span<const Component> components)
{
  // The partner ion of a pair swap is one species with its driver (the salt): the pair moves use the product
  // f_A f_B, and both carry the salt's fraction. The partner therefore takes the driver's fraction and does
  // not count in the normalization (counting it halved both fugacities of a salt inserted alone).
  // The driver is the ion with the lower index, the one that performs the moves, whichever ion names the move. A
  // pair that is named on both ions is still one pair: each was taken for a driver of its own, neither for a partner,
  // so that the salt was counted twice after all and its fugacity product was a quarter of what it should be.
  std::vector<std::optional<std::size_t>> pairDriverOf(components.size());
  std::vector<std::optional<std::size_t>> otherIonOf(components.size());
  auto drivesPairSwap = [](const Component& component)
  {
    return component.mc_moves_probabilities.getProbability(Move::Types::PairSwap) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBMC) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0;
  };
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const Component& component = components[componentId];
    if (!component.pairComponentId.has_value() || !drivesPairSwap(component)) continue;
    const std::size_t partner = component.pairComponentId.value();
    if (partner >= components.size() || partner == componentId) continue;
    const auto [driver, follower] = std::minmax({componentId, partner});
    // one fraction per salt: an ion of two pairs took the fraction of whichever was listed last
    for (const auto& [ion, other] : {std::pair{driver, follower}, std::pair{follower, driver}})
    {
      if (otherIonOf[ion].has_value() && otherIonOf[ion].value() != other)
      {
        throw std::runtime_error(std::format(
            "[System]: component '{}' is in the pair swaps of both '{}' and '{}'; it can carry the mole "
            "fraction of one salt only. Give each pair a component of its own (the same molecule defined twice).\n",
            components[ion].name, components[otherIonOf[ion].value()].name, components[other].name));
      }
      otherIonOf[ion] = other;
    }
    pairDriverOf[follower] = driver;
  }
  return pairDriverOf;
}
