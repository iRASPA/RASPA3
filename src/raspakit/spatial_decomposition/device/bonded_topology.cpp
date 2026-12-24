module;

module spatial_decomposition_device_bonded_topology;

import std;

import atom;
import molecule;
import component;
import forcefield;
import vdwparameters;
import system;
import bond_potential;
import bend_potential;
import torsion_potential;
import van_der_waals_potential;
import coulomb_potential;
import units;
import interactions_ewald;
import bond_dipole_definition;
import intra_molecular_potentials;
import intra_molecular_exclusions;

bool BondedTopology::supports(const System& system, std::string& reason)
{
  for (const Component& component : system.components)
  {
    const Potentials::IntraMolecularPotentials& potentials = component.intraMolecularPotentials;
    const char* unsupported = nullptr;
    if (!potentials.ureyBradleys.empty())
      unsupported = "Urey-Bradley";
    else if (!potentials.inversionBends.empty())
      unsupported = "inversion-bend";
    else if (!potentials.outOfPlaneBends.empty())
      unsupported = "out-of-plane-bend";
    else if (!potentials.bondBonds.empty())
      unsupported = "bond-bond";
    else if (!potentials.bondBends.empty())
      unsupported = "bond-bend";
    else if (!potentials.bondTorsions.empty())
      unsupported = "bond-torsion";
    else if (!potentials.bendBends.empty())
      unsupported = "bend-bend";
    else if (!potentials.bendTorsions.empty())
      unsupported = "bend-torsion";
    else if (!potentials.cmaps.empty())
      unsupported = "CMAP";
    if (unsupported)
    {
      reason = std::format("{} terms (component '{}')", unsupported, component.name);
      return false;
    }
    // The scaled-pair term of the bonded kernel has the Lennard-Jones form only, and these pairs are not in the pair
    // lists either. The 1-4 table is independent of the table the pair kernel checks ('parameters14').
    for (const IntraMolecularExclusions::ScaledPair& pair : potentials.exclusions.scaledPairs)
    {
      if (pair.scalingVDW == 0.0) continue;
      const VDWParameters::Type type = system.forceField
                                           .pair(static_cast<std::size_t>(component.atoms[pair.atomA].type),
                                                 static_cast<std::size_t>(component.atoms[pair.atomB].type), pair.pair14)
                                           .type;
      if (type != VDWParameters::Type::LennardJones && type != VDWParameters::Type::LennardJonesSwitched &&
          type != VDWParameters::Type::LennardJonesForceSwitched && type != VDWParameters::Type::None)
      {
        reason = std::format("non-Lennard-Jones scaled 1-4 van der Waals pairs (component '{}')", component.name);
        return false;
      }
    }
  }
  for (const Atom& atom : system.spanOfMoleculeAtoms())
  {
    if (atom.groupId != 0)
    {
      reason = "dU/dlambda group atoms";
      return false;
    }
  }
  return true;
}

std::pair<double, double> BondedTopology::Sources::corrections(double alpha, double conversion, bool charge,
                                                               bool dipoles) const
{
  const double factor = charge ? Interactions::ewaldChargeSelfPrefactor(alpha, conversion) : 0.0;
  const double self = dipoles ? Interactions::BondDipoles::selfEnergy(alpha, moments) : 0.0;
  return {self - factor * charges, -2.0 * factor * excludedProducts};
}

void BondedTopology::build(const System& system, std::optional<std::size_t> fixedSites)
{
  const bool mobile = fixedSites.has_value();
  terms.clear();
  gradientOffset.clear();
  atomGradientStart.clear();
  atomGradients.clear();
  exclusionStart.clear();
  exclusionPartners.clear();
  instanceMolecule.clear();
  molecules.clear();
  moleculeOfAtom.clear();
  massOfAtom.clear();

  // the terms of every component, flattened and grouped by kind, with the gradient slots per component atom (CSR)
  std::vector<std::uint32_t> componentAtomOffset(system.components.size(), 0);
  std::vector<std::uint32_t> componentTermOffset(system.components.size(), 0);
  std::vector<std::uint32_t> componentTerms(system.components.size(), 0);
  std::vector<std::uint32_t> componentGradients(system.components.size(), 0);
  std::vector<std::vector<std::uint32_t>> referencesPerAtom;
  const ForceField& forceField = system.forceField;
  exclusionStart.push_back(0);
  for (std::size_t c = 0; c < system.components.size(); ++c)
  {
    const Component& component = system.components[c];
    const Potentials::IntraMolecularPotentials& potentials = component.intraMolecularPotentials;
    componentAtomOffset[c] = static_cast<std::uint32_t>(referencesPerAtom.size());
    componentTermOffset[c] = static_cast<std::uint32_t>(terms.size());
    const std::size_t atomsInComponent = component.atoms.size();
    referencesPerAtom.resize(referencesPerAtom.size() + atomsInComponent);
    for (std::size_t a = 0; a < atomsInComponent; ++a)
    {
      const std::span<const std::uint32_t> partners = component.intraMolecularPotentials.exclusions.partnersOf(a);
      exclusionPartners.insert(exclusionPartners.end(), partners.begin(), partners.end());
      exclusionStart.push_back(static_cast<std::uint32_t>(exclusionPartners.size()));
    }
    std::uint32_t gradients = 0;
    auto addTerm = [&](std::uint32_t kind, std::size_t type, std::span<const std::size_t> identifiers,
                       std::span<const double> values)
    {
      Term term{};
      term.kind = kind;
      term.type = static_cast<std::uint32_t>(type);
      for (std::size_t k = 0; k < identifiers.size(); ++k) term.atoms[k] = static_cast<std::uint32_t>(identifiers[k]);
      for (std::size_t k = 0; k < std::min<std::size_t>(values.size(), 6); ++k)
      {
        term.parameters[k] = static_cast<float>(values[k]);
      }
      terms.push_back(term);
      gradientOffset.push_back(gradients);
      for (std::uint32_t role = 0; role < identifiers.size(); ++role)
      {
        referencesPerAtom[componentAtomOffset[c] + identifiers[role]].push_back(gradients + role);
      }
      gradients += static_cast<std::uint32_t>(identifiers.size());
    };
    for (const BondPotential& bond : potentials.bonds)
    {
      addTerm(0, std::to_underlying(bond.type), bond.identifiers, bond.parameters);
    }
    for (const BendPotential& bend : potentials.bends)
    {
      addTerm(1, std::to_underlying(bend.type), bend.identifiers, bend.parameters);
    }
    for (const TorsionPotential& torsion : potentials.torsions)
    {
      addTerm(2, std::to_underlying(torsion.type), torsion.identifiers, torsion.parameters);
    }
    for (const TorsionPotential& torsion : potentials.improperTorsions)
    {
      addTerm(3, std::to_underlying(torsion.type), torsion.identifiers, torsion.parameters);
    }
    // The scaled (1-4) pairs: the force-field pair potential of the two pseudo-atom types (the 1-4 table for a
    // pair14 pair) times the pair scaling (Potentials::intraMolecularVDW / intraMolecularCoulomb). The other
    // non-excluded pairs of the molecule are in the pair lists (DeviceStep::setExclusions); terms without
    // interaction are left out.
    for (const IntraMolecularExclusions::ScaledPair& pair : component.intraMolecularPotentials.exclusions.scaledPairs)
    {
      const std::size_t identifiers[2] = {pair.atomA, pair.atomB};
      const VDWParameters& parameters = forceField.pair(static_cast<std::size_t>(component.atoms[pair.atomA].type),
                                                        static_cast<std::size_t>(component.atoms[pair.atomB].type),
                                                        pair.pair14);
      if (pair.scalingVDW != 0.0 && (parameters.type == VDWParameters::Type::LennardJones ||
                                     parameters.type == VDWParameters::Type::LennardJonesSwitched ||
                                     parameters.type == VDWParameters::Type::LennardJonesForceSwitched))
      {
        // The switched forms are plain Lennard-Jones below the switching distance (the force switch minus a
        // constant), where the 1-4 pairs (a few Angstrom apart) always are.
        double shift = parameters.shift;
        if (parameters.type == VDWParameters::Type::LennardJonesForceSwitched)
        {
          const double rc = parameters.parameters2.x;
          const double invRc3 = 1.0 / (rc * rc * rc);
          const double invRs3 = invRc3 / parameters.parameters2.z;
          const double sigma2 = parameters.parameters.y * parameters.parameters.y;
          const double sigma6 = sigma2 * sigma2 * sigma2;
          shift = 4.0 * parameters.parameters.x * sigma6 *
                  (sigma6 * invRc3 * invRc3 * invRs3 * invRs3 - invRc3 * invRs3);
        }
        const double rc = mobile && c + 1 == system.components.size() ? forceField.cutOffFrameworkVDW
                                                                      : forceField.cutOffMoleculeVDW;
        const double values[5] = {pair.scalingVDW * 4.0 * parameters.parameters.x,
                                  parameters.parameters.y * parameters.parameters.y, pair.scalingVDW * shift, rc * rc,
                                  parameters.parameters2.y};
        addTerm(4, 0, identifiers, values);
      }
      // The Coulomb term reads the charges of the atoms (the relative positions carry them), so it follows a
      // charge the Polymerization driver changes by retyping an atom (PolymerLinkTable::retype). The term is
      // left out when it can never be non-zero: both atoms of the component uncharged, and the component has no
      // reactive group that could retype one of them to a charged pseudo-atom (the terms are instanced per
      // component, so the decision can not follow the individual molecules; the term of an uncharged pair of a
      // reactive component evaluates to zero until a retyping charges it).
      const bool charged = component.atoms[pair.atomA].charge != 0.0 && component.atoms[pair.atomB].charge != 0.0;
      const bool mayBeRetyped = !component.reactiveGroups.empty();
      if (forceField.useCharge && (charged || mayBeRetyped) &&
          !(mobile && c + 1 == system.components.size() && pair.scalingCoulomb == 0.0))
      {
        // The framework also lists a scaled 1-4 pair in its Ewald exclusions.
        const bool scaledHost = mobile && c + 1 == system.components.size() && pair.scalingCoulomb != 1.0;
        const double values[2] = {pair.scalingCoulomb, scaledHost ? 1.0 : 0.0};
        addTerm(5, 0, identifiers, values);
      }
    }
    componentTerms[c] = static_cast<std::uint32_t>(terms.size()) - componentTermOffset[c];
    componentGradients[c] = gradients;
  }
  atomGradientStart.reserve(referencesPerAtom.size() + 1);
  atomGradientStart.push_back(0);
  for (const std::vector<std::uint32_t>& references : referencesPerAtom)
  {
    atomGradients.insert(atomGradients.end(), references.begin(), references.end());
    atomGradientStart.push_back(static_cast<std::uint32_t>(atomGradients.size()));
  }

  // the molecules: their term instances are consecutive (ordered by kind within a molecule), their gradient slots
  // as well
  std::size_t instances = 0;
  numberOfGradients = 0;
  molecules.reserve(system.moleculeData.size());
  for (std::size_t m = 0; m < system.moleculeData.size(); ++m)
  {
    const Molecule& molecule = system.moleculeData[m];
    const std::size_t c = molecule.componentId;
    MoleculeInfo info{};
    info.firstAtom = static_cast<std::uint32_t>(molecule.atomIndex);
    info.numberOfAtoms = static_cast<std::uint32_t>(molecule.numberOfAtoms);
    info.atomOffset = componentAtomOffset[c];
    info.termOffset = componentTermOffset[c];
    info.instanceBase = static_cast<std::uint32_t>(instances);
    info.gradientBase = static_cast<std::uint32_t>(numberOfGradients);
    info.framework = mobile && m + 1 == system.moleculeData.size();
    molecules.push_back(info);
    instanceMolecule.insert(instanceMolecule.end(), componentTerms[c], static_cast<std::uint32_t>(m));
    moleculeOfAtom.insert(moleculeOfAtom.end(), molecule.numberOfAtoms, static_cast<std::uint32_t>(m));
    instances += componentTerms[c];
    numberOfGradients += componentGradients[c];
  }
  if (instances > std::numeric_limits<std::uint32_t>::max() || numberOfGradients > std::numeric_limits<std::uint32_t>::max())
  {
    throw std::runtime_error("[Device bonded kernel]: too many bonded term instances for 32-bit indices\n");
  }
  numberOfInstances = instances;

  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  massOfAtom.reserve(atoms.size());
  for (const Atom& atom : atoms)
    massOfAtom.push_back(static_cast<float>(system.forceField.pseudoAtoms[atom.type].mass));
  total = {};
  sources.assign(system.components.size() > 1 ? system.components.size() : 0, {});
  for (const Molecule& molecule : system.moleculeData)
  {
    const auto& component = system.components[molecule.componentId];
    auto& sums = sources.empty() ? total : sources[molecule.componentId];
    const auto local = atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    const auto fixed = mobile && molecule.atomIndex == molecules.back().firstAtom ? *fixedSites : 0uz;
    for (const auto& atom : local.subspan(fixed)) sums.charges += atom.charge * atom.charge;
    for (const auto& d : component.bondDipoles)
      if (std::max(d.A, d.B) >= fixed) sums.moments += d.magnitude * d.magnitude;
    for (const auto& pair : component.intraMolecularPotentials.exclusions.pairs)
      sums.excludedProducts += local[pair[0]].charge * local[pair[1]].charge;
  }
  for (const auto& sums : sources)
  {
    total.charges += sums.charges;
    total.moments += sums.moments;
    total.excludedProducts += sums.excludedProducts;
  }
}

void BondedTopology::layout(std::span<const std::uint32_t> originalToSorted,
                            std::vector<std::uint32_t>& referenceOfSorted) const
{
  referenceOfSorted.assign(originalToSorted.size(), 0);
  for (const MoleculeInfo& molecule : molecules)
  {
    const std::uint32_t reference = originalToSorted[molecule.firstAtom];
    for (std::uint32_t b = 0; b < molecule.numberOfAtoms; ++b)
    {
      referenceOfSorted[originalToSorted[molecule.firstAtom + b]] = reference;
    }
  }
}
