module;

module lammps_topology;

import std;

import double3;
import double3x3;
import int3;
import units;
import atom;
import atom_dynamics;
import molecule;
import simd_quatd;
import component;
import simulationbox;
import forcefield;
import vdwparameters;
import pseudo_atom;
import framework;
import fragment;
import fragment_graph;
import connectivity_table;
import intra_molecular_potentials;
import intra_molecular_exclusions;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import torsion_potential;
import inversion_bend_potential;
import out_of_plane_bend_potential;
import bond_bond_potential;
import bond_bend_potential;
import bend_bend_potential;
import bend_torsion_potential;
import van_der_waals_potential;
import coulomb_potential;
import polymer_links;
import lammps_styles;

namespace
{
using namespace LAMMPS;

template <typename Range>
std::string parameterKey(std::string_view prefix, std::size_t type, const Range &parameters)
{
  std::string key = std::format("{}|{}", prefix, type);
  for (double p : parameters) key += std::format("|{:.12g}", p);
  return key;
}

/// Tables are shared between identical potentials; the keyword is the class prefix plus a running index.
struct TableRegistry
{
  std::map<std::string, std::string> keywords{};
  std::size_t counter{0};

  std::string keywordFor(Topology &topology, const std::string &key, std::string_view prefix,
                         const std::function<std::string(std::string_view)> &body)
  {
    auto it = keywords.find(key);
    if (it != keywords.end()) return it->second;
    std::string keyword = std::format("{}{}", prefix, ++counter);
    keywords.emplace(key, keyword);
    topology.tables.emplace_back(keyword, body(keyword));
    return keyword;
  }
};

/// The LAMMPS type of a bond / bend / torsion potential on its own (no class2 promotion), tabulated when
/// LAMMPS has no analytic style for its form.
std::size_t registerBondType(Topology &topology, TableRegistry &tables, const BondPotential &bond)
{
  Term term = bondTerm(bond);
  if (term.style == "table")
  {
    term.tableKeyword = tables.keywordFor(
        topology, parameterKey("B", static_cast<std::size_t>(bond.type), bond.parameters), "B",
        [&](std::string_view keyword) { return bondTableBody(bond, keyword, topology.options.grid); });
  }
  return topology.bonds.add(term);
}

std::size_t registerBendType(Topology &topology, TableRegistry &tables, const BendPotential &bend)
{
  Term term = bendTerm(bend);
  if (term.style == "table")
  {
    term.tableKeyword = tables.keywordFor(
        topology, parameterKey("A", static_cast<std::size_t>(bend.type), bend.parameters), "A",
        [&](std::string_view keyword) { return angleTableBody(bend, keyword, topology.options.grid); });
  }
  return topology.angles.add(term);
}

std::size_t registerTorsionType(Topology &topology, TableRegistry &tables, const TorsionPotential &torsion)
{
  Term term = torsionTerm(torsion);
  if (term.style == "table")
  {
    term.tableKeyword = tables.keywordFor(
        topology, parameterKey("D", static_cast<std::size_t>(torsion.type), torsion.parameters), "D",
        [&](std::string_view keyword) { return dihedralTableBody(torsion, keyword, topology.options.grid); });
  }
  // A term that LAMMPS has only approximately is a warning of the export, not a comment at its coefficients alone
  // (as for the impropers; a term written as 'zero', a FIXED or a blocked torsion, has no energy to leave out). No
  // torsion form is written approximately at present: the one that was, a CVFF term with a multiplicity or phase
  // that is no integer, is tabulated.
  if (!term.exact && term.style != "zero" && !term.note.empty())
  {
    const std::string message = std::format("torsion: {}", term.note);
    if (std::ranges::find(topology.warnings, message) == topology.warnings.end()) topology.warnings.push_back(message);
  }
  return topology.dihedrals.add(term);
}

std::array<std::size_t, 4> sortedKey(std::span<const std::size_t> ids)
{
  std::array<std::size_t, 4> key{0, 0, 0, 0};
  for (std::size_t i = 0; i < ids.size() && i < 4; ++i) key[i] = ids[i];
  return key;
}

/// Undirected key for a triple (A,B,C) ~ (C,B,A) and a quadruple (A,B,C,D) ~ (D,C,B,A).
std::array<std::size_t, 4> canonicalKey(std::span<const std::size_t> ids)
{
  std::array<std::size_t, 4> key = sortedKey(ids);
  std::array<std::size_t, 4> reversed = key;
  std::reverse(reversed.begin(), reversed.begin() + static_cast<std::ptrdiff_t>(ids.size()));
  return std::min(key, reversed);
}

/// Adds the bonded terms of one molecule instance (or of the framework) to the topology.
///
/// 'globalId' maps a template atom index onto the 1-based LAMMPS atom id of this instance. Types are
/// deduplicated through the topology's type tables, so calling this once per instance is cheap.
void addBondedTerms(Topology &topology, TableRegistry &tables, const Potentials::IntraMolecularPotentials &intra,
                    const std::function<std::size_t(std::size_t)> &globalId, std::string_view label,
                    bool warn)
{
  auto warning = [&](std::string message)
  {
    if (warn) topology.warnings.push_back(std::format("{}: {}", label, message));
  };

  auto ids2 = [&](std::span<const std::size_t> ids, const std::array<std::size_t, 4> &order = {0, 1, 2, 3})
  {
    std::array<std::size_t, 4> out{0, 0, 0, 0};
    for (std::size_t i = 0; i < ids.size(); ++i) out[i] = globalId(ids[order[i]]);
    return out;
  };

  // ---- bonds --------------------------------------------------------------------------------------
  for (const BondPotential &bond : intra.bonds)
  {
    const std::size_t type = registerBondType(topology, tables, bond);
    if (bond.type == BondType::Fixed &&
        std::find(topology.shakeBondTypes.begin(), topology.shakeBondTypes.end(), type) ==
            topology.shakeBondTypes.end())
    {
      topology.shakeBondTypes.push_back(type);
    }
    topology.bondList.push_back({type, ids2(bond.identifiers)});
  }

  // ---- cross terms indexed by their central triple / quadruple -----------------------------------------
  std::map<std::array<std::size_t, 4>, const BondBondPotential *> bondBondByTriple{};
  std::map<std::array<std::size_t, 4>, const BondBendPotential *> bondBendByTriple{};
  std::map<std::array<std::size_t, 4>, const BendTorsionPotential *> bendTorsionByQuad{};
  for (const BondBondPotential &term : intra.bondBonds)
  {
    bondBondByTriple[canonicalKey(std::span<const std::size_t>(term.identifiers))] = &term;
  }
  for (const BondBendPotential &term : intra.bondBends)
  {
    bondBendByTriple[canonicalKey(std::span<const std::size_t>(term.identifiers).first(3))] = &term;
  }
  for (const BendTorsionPotential &term : intra.bendTorsions)
  {
    bendTorsionByQuad[canonicalKey(std::span<const std::size_t>(term.identifiers))] = &term;
  }
  std::set<const void *> consumedCross{};

  // ---- bends (with class2 promotion when a CFF bond-bond / bond-bend cross term sits on the triple) ----
  for (const BendPotential &bend : intra.bends)
  {
    std::span<const std::size_t> ids(bend.identifiers);
    const std::array<std::size_t, 4> key = canonicalKey(ids);
    const BondBondPotential *bondBond = bondBondByTriple.contains(key) ? bondBondByTriple.at(key) : nullptr;
    const BondBendPotential *bondBend = bondBendByTriple.contains(key) ? bondBendByTriple.at(key) : nullptr;

    Term term = bendTerm(bend);
    std::array<std::size_t, 3> order{0, 1, 2};
    if (bondBond || bondBend)
    {
      std::optional<std::string> class2 = bendClass2(bend);
      std::optional<std::string> bb = bondBond ? bondBondClass2(*bondBond) : std::optional<std::string>{};
      // the two cross terms may name the bend from opposite ends: the orientation is that of the bond-bond term
      // (below), and a bond-bend term named the other way has its two bonds exchanged
      const bool bondBendReversed = bondBond && bondBend && bondBend->identifiers[0] != bondBond->identifiers[0];
      std::optional<std::string> ba = bondBend ? bondBendClass2(*bondBend, bend.parameters[1], bondBendReversed)
                                               : std::optional<std::string>{};
      if (class2.has_value() && (!bondBond || bb.has_value()) && (!bondBend || ba.has_value()))
      {
        // the cross term fixes the A-B-C orientation (r1 belongs to the first bond)
        const std::array<std::size_t, 3> crossIds = bondBond
                                                        ? bondBond->identifiers
                                                        : std::array<std::size_t, 3>{bondBend->identifiers[0],
                                                                                     bondBend->identifiers[1],
                                                                                     bondBend->identifiers[2]};
        if (crossIds[0] != bend.identifiers[0]) order = {2, 1, 0};
        term = Term{};
        term.style = "class2";
        term.coefficients = *class2;
        term.extra["bb"] = bb.value_or("0.0 0.0 0.0");
        term.extra["ba"] = ba.value_or("0.0 0.0 0.0 0.0");
        if (bondBend && std::abs(bondBend->parameters[0] - bend.parameters[1]) > 1e-8)
        {
          term.exact = false;
          term.note = "class2 uses the angle's theta0 for the bond-angle cross term (RASPA value differs)";
          warning(std::format("bend {}-{}-{}: {}", bend.identifiers[0], bend.identifiers[1], bend.identifiers[2],
                              term.note));
        }
        if (bondBond) consumedCross.insert(bondBond);
        if (bondBend) consumedCross.insert(bondBend);
      }
      else
      {
        warning("bond-bond / bond-bend cross term on a bend that is not of class2 form; cross term dropped");
      }
    }
    if (term.style == "table")
    {
      term.tableKeyword = tables.keywordFor(
          topology, parameterKey("A", static_cast<std::size_t>(bend.type), bend.parameters), "A",
          [&](std::string_view keyword) { return angleTableBody(bend, keyword, topology.options.grid); });
    }
    const std::size_t type = topology.angles.add(term);
    if (bend.type == BendType::Fixed &&
        std::find(topology.shakeAngleTypes.begin(), topology.shakeAngleTypes.end(), type) ==
            topology.shakeAngleTypes.end())
    {
      topology.shakeAngleTypes.push_back(type);
    }
    topology.angleList.push_back({type, ids2(ids, {order[0], order[1], order[2], 3})});
  }

  // ---- Urey-Bradley: an angle of style charmm with K = 0 on the triple A-B-C ---------------------------
  for (const UreyBradleyPotential &ureyBradley : intra.ureyBradleys)
  {
    const std::size_t A = ureyBradley.identifiers[0], C = ureyBradley.identifiers[1];
    std::optional<std::size_t> B{};
    for (const BendPotential &bend : intra.bends)
    {
      if ((bend.identifiers[0] == A && bend.identifiers[2] == C) ||
          (bend.identifiers[0] == C && bend.identifiers[2] == A))
      {
        B = bend.identifiers[1];
        break;
      }
    }
    if (!B.has_value())
    {
      warning(std::format("Urey-Bradley {}-{} has no matching bend; dropped", A, C));
      continue;
    }
    Term term = ureyBradleyTerm(ureyBradley);
    // A term that LAMMPS does not have, or has only approximately, is a warning of the export, as for the
    // torsions: for these terms, the inversion bends and the bend-bend terms below it was a comment in the
    // coefficients alone, so that a term with energy was left out, or a fixed distance was not held, without a
    // word in the warnings of the export.
    if (!term.exact && !term.note.empty())
    {
      warning(std::format("Urey-Bradley {}-{}: {}", A, C, term.note));
    }
    const std::size_t type = topology.angles.add(term);
    topology.angleList.push_back({type, {globalId(A), globalId(*B), globalId(C), 0}});
  }

  // ---- torsions (class2 promotion when a CFF bend-torsion cross term sits on the quadruple) ------------
  for (const TorsionPotential &torsion : intra.torsions)
  {
    std::span<const std::size_t> ids(torsion.identifiers);
    const std::array<std::size_t, 4> key = canonicalKey(ids);
    const BendTorsionPotential *bendTorsion = bendTorsionByQuad.contains(key) ? bendTorsionByQuad.at(key) : nullptr;

    Term term = torsionTerm(torsion);
    std::array<std::size_t, 4> order{0, 1, 2, 3};
    if (bendTorsion)
    {
      std::optional<std::string> class2 = torsionClass2(torsion);
      std::optional<std::string> aat = bendTorsionClass2(*bendTorsion);
      if (class2.has_value() && aat.has_value())
      {
        if (bendTorsion->identifiers[0] != torsion.identifiers[0]) order = {3, 2, 1, 0};
        term = Term{};
        term.style = "class2";
        term.coefficients = *class2;
        term.extra["mbt"] = "0.0 0.0 0.0 0.0";
        term.extra["ebt"] = "0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0";
        term.extra["at"] = "0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0";
        term.extra["aat"] = *aat;
        term.extra["bb13"] = "0.0 0.0 0.0";
        consumedCross.insert(bendTorsion);
      }
      else
      {
        warning("bend-torsion cross term on a torsion that is not of class2 (CFF) form; cross term dropped");
      }
    }
    if (term.style == "table")
    {
      term.tableKeyword = tables.keywordFor(
          topology, parameterKey("D", static_cast<std::size_t>(torsion.type), torsion.parameters), "D",
          [&](std::string_view keyword) { return dihedralTableBody(torsion, keyword, topology.options.grid); });
    }
    // (a term that LAMMPS has only approximately is a warning of the export: see 'registerTorsionType')
    if (!term.exact && term.style != "zero" && !term.note.empty())
    {
      warning(std::format("torsion {}-{}-{}-{}: {}", torsion.identifiers[0], torsion.identifiers[1],
                          torsion.identifiers[2], torsion.identifiers[3], term.note));
    }
    const std::size_t type = topology.dihedrals.add(term);
    topology.dihedralList.push_back({type, ids2(ids, order)});
  }

  // ---- impropers: improper torsions, inversion bends, out-of-plane bends, CFF bend-bend ---------------
  for (const TorsionPotential &improper : intra.improperTorsions)
  {
    for (const Term &term : improperTorsionTerms(improper))
    {
      // a term that is left out is a warning of the export, not a comment in the coefficients alone (a FIXED or
      // blocked term has no energy to leave out)
      if (term.style == "zero" && !term.exact && improper.type != TorsionType::Fixed &&
          improper.type != TorsionType::CVFFBlocked)
      {
        warning(std::format("improper torsion {}-{}-{}-{}: {}", improper.identifiers[0], improper.identifiers[1],
                            improper.identifiers[2], improper.identifiers[3], term.note));
      }
      const std::size_t type = topology.impropers.add(term);
      topology.improperList.push_back({type, ids2(improper.identifiers)});
    }
  }
  for (const InversionBendPotential &inversion : intra.inversionBends)
  {
    Term term = inversionBendTerm(inversion);
    if (!term.exact && !term.note.empty())
    {
      warning(std::format("inversion bend {}-{}-{}-{}: {}", inversion.identifiers[0], inversion.identifiers[1],
                          inversion.identifiers[2], inversion.identifiers[3], term.note));
    }
    const std::size_t type = topology.impropers.add(term);
    topology.improperList.push_back({type, ids2(inversion.identifiers, term.atomOrder)});
  }
  for (const OutOfPlaneBendPotential &outOfPlane : intra.outOfPlaneBends)
  {
    Term term = outOfPlaneBendTerm(outOfPlane);
    const std::size_t type = topology.impropers.add(term);
    topology.improperList.push_back({type, ids2(outOfPlane.identifiers)});
  }
  for (const BendBendPotential &bendBend : intra.bendBends)
  {
    std::optional<std::string> aa = bendBendClass2(bendBend);
    Term term{};
    if (aa.has_value())
    {
      term.style = "class2";
      term.coefficients = "0.0 0.0";
      term.extra["aa"] = *aa;
    }
    else
    {
      term.style = "zero";
      term.exact = false;
      term.note = "bend-bend cross term without class2 form dropped";
      warning(std::format("bend-bend {}-{}-{}-{}: {}", bendBend.identifiers[0], bendBend.identifiers[1],
                          bendBend.identifiers[2], bendBend.identifiers[3], term.note));
    }
    const std::size_t type = topology.impropers.add(term);
    topology.improperList.push_back({type, ids2(bendBend.identifiers)});
  }

  // ---- what could not be mapped ---------------------------------------------------------------------
  for (const BondBondPotential &term : intra.bondBonds)
  {
    if (!consumedCross.contains(&term)) warning("bond-bond cross term without matching bend dropped");
  }
  for (const BondBendPotential &term : intra.bondBends)
  {
    if (!consumedCross.contains(&term)) warning("bond-bend cross term without matching bend dropped");
  }
  for (const BendTorsionPotential &term : intra.bendTorsions)
  {
    if (!consumedCross.contains(&term)) warning("bend-torsion cross term without matching torsion dropped");
  }
  if (!intra.bondTorsions.empty()) warning("bond-torsion (MM3) cross terms have no LAMMPS equivalent; dropped");
  if (!intra.cmaps.empty())
    warning(std::format("{} CMAP terms are not exported (LAMMPS needs 'fix cmap' with a separate map file); dropped",
                        intra.cmaps.size()));
}

/// Bond-graph separations up to 'maximum' from every atom (BFS).
std::vector<std::vector<std::size_t>> bondSeparations(const ConnectivityTable &connectivity, std::size_t n,
                                                      std::size_t maximum)
{
  std::vector<std::vector<std::size_t>> result(n, std::vector<std::size_t>(n, maximum + 1));
  for (std::size_t start = 0; start < n; ++start)
  {
    std::vector<std::size_t> &row = result[start];
    row[start] = 0;
    std::deque<std::size_t> queue{start};
    while (!queue.empty())
    {
      const std::size_t current = queue.front();
      queue.pop_front();
      if (row[current] >= maximum) continue;
      for (std::size_t neighbor : connectivity.findAllNeighbors(current))
      {
        if (row[neighbor] > row[current] + 1)
        {
          row[neighbor] = row[current] + 1;
          queue.push_back(neighbor);
        }
      }
    }
  }
  return result;
}

struct ComponentSpecial
{
  bool present{false};
  bool standard{true};
  double vdw14{0.0}, coul14{0.0};
  /// Whether the factors say anything: 'vdw14' scales the 1-4 pairs that interact, and 'coul14' those of them with
  /// a charge on either atom. A component without such pairs has a factor that nothing is multiplied by.
  bool has14VDW{false}, has14Coulomb{false};
  std::vector<IntraMolecularExclusions::ScaledPair> pairs14{};  ///< every non-excluded 1-4 pair with its scaling
};

/// Compares a component's intramolecular non-bonded model with LAMMPS's special_bonds pattern.
///
/// RASPA excludes 1-2, 1-3 and same-rigid-fragment pairs, scales the 1-4 pairs with the component's 1-4 scaling
/// (or a per-pair override) and computes every other pair at full strength. LAMMPS excludes 1-2 and 1-3 via
/// special_bonds, scales 1-4 with a single global factor and computes everything else at full strength. The
/// deviations are all in the scaled pairs of the exclusion topology.
ComponentSpecial analyseSpecial(const Component &component, bool useCharge, std::vector<std::string> &warnings)
{
  ComponentSpecial result{};
  const Potentials::IntraMolecularPotentials &intra = component.intraMolecularPotentials;
  if (component.rigid || intra.bonds.empty()) return result;
  result.present = true;

  const std::size_t n = component.atoms.size();
  const std::vector<std::vector<std::size_t>> separation = bondSeparations(component.connectivityTable, n, 4);
  // (In a force field that does not use the charges no pair is one of two charges: the component then holds a
  // Coulomb factor of one for every pair, whatever its 1-4 factor is, and the two were held against each other,
  // "non-uniform 1-4 Coulomb scaling", which sent the Van der Waals pairs to the pair list.)
  const bool charged = useCharge && std::any_of(component.atoms.begin(), component.atoms.end(),
                                                [](const Atom &a) { return std::abs(a.charge) > 0.0; });
  // (a Coulomb factor scales a pair of two charges: on a pair with an atom without charge it is no statement)
  const auto chargedPair = [&](std::size_t a, std::size_t b)
  { return useCharge && std::abs(component.atoms[a].charge) > 0.0 && std::abs(component.atoms[b].charge) > 0.0; };

  // every 1-4 pair carries the component's 1-4 scaling unless overridden (an override equal to (1, 1) is not a
  // scaled pair: then the 1-4 scaling is non-uniform as well)
  const std::vector<std::array<std::size_t, 2>> pairs14 = IntraMolecularExclusions::pairs14(component.connectivityTable);
  const double vdw14 = component.intra14VanDerWaalsScaling;
  const double coul14 = component.intra14ChargeChargeScaling;
  bool inconsistent = false;

  for (const IntraMolecularExclusions::ScaledPair &pair : intra.exclusions.scaledPairs)
  {
    const std::size_t A = pair.atomA;
    const std::size_t B = pair.atomB;
    const std::size_t s = separation[A][B];
    // a pair with its own 1-4 pair parameters is not a special_bonds scaling of the regular pair
    if (pair.pair14) result.standard = false;
    if (s == 3)
    {
      if (std::abs(vdw14 - pair.scalingVDW) > 1e-12) result.standard = false;
      if (chargedPair(A, B) && std::abs(coul14 - pair.scalingCoulomb) > 1e-12)
      {
        inconsistent = true;
        warnings.push_back(std::format("{}: non-uniform 1-4 Coulomb scaling; special_bonds is global", component.name));
      }
    }
    else
    {
      if (std::abs(pair.scalingVDW - 1.0) > 1e-12)
      {
        inconsistent = true;
        warnings.push_back(std::format("{}: VDW pair {}-{} beyond 1-4 has scaling {}; LAMMPS applies the full pair",
                                       component.name, A, B, pair.scalingVDW));
      }
      if (charged && std::abs(pair.scalingCoulomb - 1.0) > 1e-12) inconsistent = true;
    }
  }
  // 1-4 pairs that are not scaled pairs interact at full strength: non-uniform unless the 1-4 scaling is one
  std::size_t unscaled14 = 0;
  std::size_t unscaledCharged14 = 0;
  for (const std::array<std::size_t, 2> &pair : pairs14)
  {
    if (intra.exclusions.isExcluded(pair[0], pair[1])) continue;
    // The factors of this component are those of its 1-4 pairs that interact, and the Coulomb factor that of the
    // pairs of two charges. They were taken from every flexible component with a bond: the Coulomb factor of an
    // alkane without charges, or both factors of a molecule of three atoms, which has no 1-4 pair, then stood for
    // the factors of the system, and next to a charged molecule with other factors the export wrote
    // 'special_bonds ... coul 0.0 0.0 0': no 1-4 Coulomb interaction in LAMMPS for the molecule that has them.
    result.has14VDW = true;
    if (chargedPair(pair[0], pair[1])) result.has14Coulomb = true;
    const IntraMolecularExclusions::ScaledPair scaling = intra.exclusions.scalingOf(pair[0], pair[1]);
    if (scaling.scalingVDW == 1.0 && scaling.scalingCoulomb == 1.0 && !scaling.pair14)
    {
      ++unscaled14;
      if (chargedPair(pair[0], pair[1])) ++unscaledCharged14;
    }
  }
  if ((unscaled14 > 0 && std::abs(vdw14 - 1.0) > 1e-12) || (unscaledCharged14 > 0 && std::abs(coul14 - 1.0) > 1e-12))
  {
    result.standard = false;
  }

  // pairs RASPA excludes because they sit inside one rigid fragment but that LAMMPS will compute
  std::size_t rigidExcluded = 0;
  for (const std::array<std::uint32_t, 2> &pair : component.intraMolecularPotentials.exclusions.pairs)
  {
    if (separation[pair[0]][pair[1]] >= 3) ++rigidExcluded;
  }
  if (rigidExcluded > 0)
  {
    warnings.push_back(std::format("{}: {} intramolecular pairs beyond 1-3 are excluded in RASPA (same rigid "
                                   "fragment) but will be computed by LAMMPS{}",
                                   component.name, rigidExcluded,
                                   charged ? " (VDW and Coulomb)" : ""));
  }
  if (inconsistent) result.standard = false;

  result.vdw14 = vdw14;
  result.coul14 = coul14;
  // every 1-4 pair with its scaling (the plain pairs at full strength): when the mixture has no single 1-4 factor
  // the pairs of every component, the standard ones included, are listed explicitly
  for (const std::array<std::size_t, 2>& pair : pairs14)
  {
    if (intra.exclusions.isExcluded(pair[0], pair[1])) continue;
    result.pairs14.push_back(intra.exclusions.scalingOf(pair[0], pair[1]));
  }
  return result;
}

/// Merges the polymer overlay of a polymerization into the topology: the monomer terms whose parameters changed
/// with the retyping of the reacted atoms take the product parameters (the type of the existing entry changes),
/// and the polymer bonds with their bends and torsions are appended. The overlay indexes the atoms of the
/// molecule span; 'lammpsIdOfMoleculeAtom' maps them onto the exported atoms.
void mergePolymerOverlay(Topology &topology, TableRegistry &tables, const PolymerLinkTable &links,
                         std::span<const std::size_t> lammpsIdOfMoleculeAtom)
{
  // the LAMMPS ids of the atoms of a term (all zero when one of them is not exported)
  auto ids = [&]<std::size_t N>(const std::array<std::uint32_t, N> &atoms)
  {
    std::array<std::size_t, 4> out{0, 0, 0, 0};
    for (std::size_t i = 0; i < N; ++i)
    {
      const std::size_t id = atoms[i] < lammpsIdOfMoleculeAtom.size() ? lammpsIdOfMoleculeAtom[atoms[i]] : 0;
      if (id == 0) return std::array<std::size_t, 4>{0, 0, 0, 0};
      out[i] = id;
    }
    return out;
  };
  std::size_t dropped = 0;

  // ---- retyped monomer terms: the existing entries take the product parameters -------------------------
  if (!links.overrideBonds.empty() || !links.overrideBends.empty() || !links.overrideTorsions.empty())
  {
    auto index = [](std::span<const BondedEntry> entries, std::size_t arity)
    {
      std::map<std::array<std::size_t, 4>, std::size_t> result{};
      for (std::size_t i = 0; i < entries.size(); ++i)
      {
        // the first entry on the atoms is the bend / torsion itself (a Urey-Bradley on the triple comes after)
        result.emplace(canonicalKey(std::span<const std::size_t>(entries[i].atoms).first(arity)), i);
      }
      return result;
    };
    const std::map<std::array<std::size_t, 4>, std::size_t> bondIndex = index(topology.bondList, 2);
    const std::map<std::array<std::size_t, 4>, std::size_t> angleIndex = index(topology.angleList, 3);
    const std::map<std::array<std::size_t, 4>, std::size_t> dihedralIndex = index(topology.dihedralList, 4);
    std::size_t missing = 0;
    // the terms switched off by a broken bond (the replacement is the zero potential) are removed from the lists;
    // the overrides of a term come in the order of the reactions (a term retyped twice: two entries), the last
    // one is the one exported
    std::set<std::size_t> removedBonds{}, removedAngles{}, removedDihedrals{};
    std::set<std::size_t> retypedBonds{}, retypedAngles{}, retypedDihedrals{};

    for (const PolymerLinkTable::OverrideBondTerm &term : links.overrideBonds)
    {
      const std::array<std::size_t, 4> atoms = ids(term.atoms);
      if (atoms[0] == 0) { ++dropped; continue; }
      auto it = bondIndex.find(canonicalKey(std::span<const std::size_t>(atoms).first(2)));
      if (it == bondIndex.end()) { ++missing; continue; }
      if (term.replacement.type == BondType::None)
      {
        removedBonds.insert(it->second);
        continue;
      }
      topology.bondList[it->second].type = registerBondType(topology, tables, term.replacement);
      retypedBonds.insert(it->second);
    }
    for (const PolymerLinkTable::OverrideBendTerm &term : links.overrideBends)
    {
      const std::array<std::size_t, 4> atoms = ids(term.atoms);
      if (atoms[0] == 0) { ++dropped; continue; }
      auto it = angleIndex.find(canonicalKey(std::span<const std::size_t>(atoms).first(3)));
      if (it == angleIndex.end()) { ++missing; continue; }
      if (term.replacement.type == BendType::Fixed || term.replacement.type == BendType::Rigid)
      {
        removedAngles.insert(it->second);
        continue;
      }
      BondedEntry &entry = topology.angleList[it->second];
      entry.type = registerBendType(topology, tables, term.replacement);
      entry.atoms = atoms;  // a class2-promoted entry may have been reversed; the plain term has no orientation
      retypedAngles.insert(it->second);
    }
    for (const PolymerLinkTable::OverrideTorsionTerm &term : links.overrideTorsions)
    {
      const std::array<std::size_t, 4> atoms = ids(term.atoms);
      if (atoms[0] == 0) { ++dropped; continue; }
      auto it = dihedralIndex.find(canonicalKey(std::span<const std::size_t>(atoms)));
      if (it == dihedralIndex.end()) { ++missing; continue; }
      if (term.replacement.type == TorsionType::Fixed)
      {
        removedDihedrals.insert(it->second);
        continue;
      }
      BondedEntry &entry = topology.dihedralList[it->second];
      entry.type = registerTorsionType(topology, tables, term.replacement);
      entry.atoms = atoms;
      retypedDihedrals.insert(it->second);
    }
    for (std::size_t j : removedBonds) retypedBonds.erase(j);
    for (std::size_t j : removedAngles) retypedAngles.erase(j);
    for (std::size_t j : removedDihedrals) retypedDihedrals.erase(j);
    topology.polymerOverrides += retypedBonds.size() + retypedAngles.size() + retypedDihedrals.size();
    if (missing > 0)
    {
      topology.warnings.push_back(std::format(
          "polymer overlay: {} retyped monomer terms have no matching entry in the exported topology; the monomer "
          "parameters are kept for them",
          missing));
    }
    // a Urey-Bradley on the triple of a removed angle shares its atoms: remove it too (it follows the angle)
    if (!removedAngles.empty())
    {
      std::set<std::array<std::size_t, 4>> removedKeys{};
      for (std::size_t j : removedAngles)
      {
        removedKeys.insert(canonicalKey(std::span<const std::size_t>(topology.angleList[j].atoms).first(3)));
      }
      for (std::size_t i = 0; i < topology.angleList.size(); ++i)
      {
        if (removedKeys.contains(canonicalKey(std::span<const std::size_t>(topology.angleList[i].atoms).first(3))))
        {
          removedAngles.insert(i);
        }
      }
    }
    auto erase = [](std::vector<BondedEntry> &list, const std::set<std::size_t> &removed)
    {
      if (removed.empty()) return;
      std::vector<BondedEntry> kept{};
      kept.reserve(list.size() - removed.size());
      for (std::size_t i = 0; i < list.size(); ++i)
      {
        if (!removed.contains(i)) kept.push_back(list[i]);
      }
      list = std::move(kept);
    };
    erase(topology.bondList, removedBonds);
    erase(topology.angleList, removedAngles);
    erase(topology.dihedralList, removedDihedrals);
    topology.polymerBrokenTerms += removedBonds.size() + removedAngles.size() + removedDihedrals.size();
  }

  // ---- the polymer bonds with their bends and torsions ------------------------------------------------
  for (const PolymerLinkTable::LinkBondTerm &term : links.linkBonds)
  {
    if (term.endStep) continue;
    const std::array<std::size_t, 4> atoms = ids(term.atoms);
    if (atoms[0] == 0) { ++dropped; continue; }
    topology.bondList.push_back({registerBondType(topology, tables, term.potential), atoms});
    ++topology.polymerBonds;
  }
  for (const PolymerLinkTable::LinkBendTerm &term : links.linkBends)
  {
    if (term.endStep) continue;
    const std::array<std::size_t, 4> atoms = ids(term.atoms);
    if (atoms[0] == 0) { ++dropped; continue; }
    topology.angleList.push_back({registerBendType(topology, tables, term.potential), atoms});
  }
  for (const PolymerLinkTable::LinkTorsionTerm &term : links.linkTorsions)
  {
    if (term.endStep) continue;
    const std::array<std::size_t, 4> atoms = ids(term.atoms);
    if (atoms[0] == 0) { ++dropped; continue; }
    topology.dihedralList.push_back({registerTorsionType(topology, tables, term.potential), atoms});
  }
  if (dropped > 0)
  {
    topology.warnings.push_back(
        std::format("polymer overlay: {} terms on atoms that are not exported were dropped", dropped));
  }

  // ---- what LAMMPS cannot carry -----------------------------------------------------------------------
  if (links.chiralForceConstant > 0.0 && !links.stereoCentres.empty())
  {
    topology.warnings.push_back(std::format(
        "polymer overlay: {} stereocentre restraints have no LAMMPS equivalent; dropped", links.stereoCentres.size()));
  }
  if (links.rampsActive())
  {
    topology.warnings.push_back(
        "polymer overlay: bonds formed less than 'RelaxationSteps' ago are still ramped in by RASPA (lambda < 1); "
        "their terms are written at full strength");
  }
}

std::string sanitize(std::string_view name)
{
  std::string out{};
  for (char c : name) out += (std::isalnum(static_cast<unsigned char>(c)) ? c : '_');
  if (out.empty() || std::isdigit(static_cast<unsigned char>(out.front()))) out = "c" + out;
  return out;
}
}  // namespace

namespace LAMMPS
{
std::size_t TypeTable::add(const Term &term)
{
  const std::string key = term.key();
  auto it = index.find(key);
  if (it != index.end()) return it->second;
  types.push_back(term);
  index.emplace(key, types.size());
  return types.size();
}

std::vector<std::string> TypeTable::styles() const
{
  std::vector<std::string> result{};
  for (const Term &term : types)
  {
    if (std::find(result.begin(), result.end(), term.style) == result.end()) result.push_back(term.style);
  }
  return result;
}

bool TypeTable::hasStyle(std::string_view style) const
{
  return std::any_of(types.begin(), types.end(), [&](const Term &t) { return t.style == style; });
}

std::vector<std::string> Topology::pairStyles() const
{
  std::vector<std::string> result{};
  for (const PairEntry &pair : pairs)
  {
    if (pair.term.style == "zero") continue;
    if (std::find(result.begin(), result.end(), pair.term.style) == result.end()) result.push_back(pair.term.style);
  }
  return result;
}

bool Topology::pairCoefficientsInDataFile() const
{
  // (with listed 1-4 pairs the pair style is 'hybrid/overlay', under which every coefficient line names its
  // sub-style: the lines of the data file cannot)
  if (!pairList.empty()) return false;
  const std::vector<std::string> styles = pairStyles();
  const bool anyZero = std::any_of(pairs.begin(), pairs.end(), [](const PairEntry &p) { return p.term.style == "zero"; });
  return styles.size() == 1 && styles.front() != "table" && !anyZero;
}

Topology buildTopology(std::span<const Component> components, std::span<const Atom> atomData,
                       std::span<const std::uint32_t> atomTags, std::span<const AtomDynamics> atomDynamics,
                       std::span<const Molecule> moleculeData, const SimulationBox& simulationBox,
                       const ForceField& forceField, std::span<const std::size_t> numberOfIntegerMoleculesPerComponent,
                       const std::optional<Framework>& framework, ExportOptions options,
                       const PolymerLinkTable* polymerLinks, std::span<const GroupState> groupData,
                       std::span<const GroupState> frameworkGroupData)
{
  if (atomTags.size() != atomData.size())
  {
    throw std::runtime_error(std::format("LAMMPS export: {} tags for {} atoms\n", atomTags.size(), atomData.size()));
  }
  // the LAMMPS atom id of the atom at storage index 'a': its persistent tag, one-based
  auto lammpsId = [&](std::size_t a) { return static_cast<std::size_t>(atomTags[a]) + 1; };

  // a rigid body moves as one: v_i = v_com + omega x (r_i - r_com), with the body-frame angular velocity
  // omega = (1/2) I^-1 vec(p^* q) of the quaternion momentum (as in the rotational kinetic energy) turned into the
  // laboratory frame
  auto bodyVelocity = [](const double3& velocity, const simd_quatd& orientation, const simd_quatd& orientationMomentum,
                         const double3& centerOfMass, const double3& inverseInertia, const double3& position)
  {
    simd_quatd p = orientationMomentum;
    p.r = -p.r;
    const simd_quatd pq = p * orientation;
    const double3 bodyAngularVelocity = 0.5 * double3(pq.ix, pq.iy, pq.iz) * inverseInertia;
    const double3 angularVelocity = double3x3::buildRotationMatrixInverse(orientation) * bodyAngularVelocity;
    return velocity + double3::cross(angularVelocity, position - centerOfMass);
  };

  Topology topology{};
  topology.options = std::move(options);
  TableRegistry tables{};

  // The files are written in 'units real'. Reduced units have no Angstrom, femtosecond or kcal/mol to be turned
  // into: the conversion factors are all one, and the box and the positions came out 1e10 times their size next
  // to sizes and cut-offs that were left as they were.
  if (Units::unitSystem == Units::System::ReducedUnits)
  {
    throw std::runtime_error(
        "LAMMPS export: the files are written in 'units real' (Angstrom, kcal/mol), which a system in reduced "
        "units can not be converted to\n");
  }
  const double toAngstrom = Units::LengthConversionFactor * 1e10;
  const double toAngstromPerFemtosecond = Units::VelocityConversionFactor * 1e-5;

  // ---- box --------------------------------------------------------------------------------------------
  {
    const double3 lengths = simulationBox.lengths() * toAngstrom;
    const double3 angles = simulationBox.angles();
    const double xy = lengths.y * std::cos(angles.z);
    const double xz = lengths.z * std::cos(angles.y);
    const double yz = (lengths.y * lengths.z * std::cos(angles.x) - xy * xz) / (lengths.y * std::sin(angles.z));
    topology.triclinic = (std::abs(xy) > 1e-10) || (std::abs(xz) > 1e-10) || (std::abs(yz) > 1e-10);
    topology.lengths = lengths;
    if (topology.triclinic)
    {
      topology.xy = xy;
      topology.xz = xz;
      topology.yz = yz;
      topology.lengths.y = std::sqrt(lengths.y * lengths.y - xy * xy);
      topology.lengths.z = std::sqrt(lengths.z * lengths.z - xz * xz - yz * yz);
      // The tilt factors are written as the cell has them. LAMMPS takes a box that is skewed by more than half a
      // box length since the end of 2022, with a warning that it runs inefficiently, and refused to read one
      // before that. The box is not brought to the equivalent one of a smaller skew here (the positions and the
      // image flags of every atom would have to follow it): it is said in the warnings of the export, which had
      // nothing on it.
      const double slack = 1.0 + 1.0e-10;
      if (std::abs(xy) > 0.5 * slack * topology.lengths.x || std::abs(xz) > 0.5 * slack * topology.lengths.x ||
          std::abs(yz) > 0.5 * slack * topology.lengths.y)
      {
        topology.warnings.push_back(std::format(
            "the box is skewed by more than half a box length (xy {:.6f}, xz {:.6f}, yz {:.6f} for lx {:.6f}, ly "
            "{:.6f}); LAMMPS versions before 2023 do not read such a box, later ones run it inefficiently",
            xy, xz, yz, topology.lengths.x, topology.lengths.y));
      }
    }
  }

  // ---- masses -----------------------------------------------------------------------------------------
  for (const PseudoAtom &pseudoAtom : forceField.pseudoAtoms)
  {
    topology.masses.emplace_back(pseudoAtom.name, pseudoAtom.mass);
  }

  // ---- force-field settings ---------------------------------------------------------------------------
  topology.useCharge = forceField.useCharge;
  topology.mixingRule = forceField.mixingRule;
  topology.chargeMethod = forceField.chargeMethod;
  topology.cutOffVDW = forceField.cutOffMoleculeVDW;
  topology.cutOffFrameworkVDW = forceField.cutOffFrameworkVDW;
  topology.cutOffCoulomb = forceField.cutOffCoulomb;
  topology.ewaldPrecision = forceField.EwaldPrecision;
  topology.alpha = forceField.EwaldAlpha;
  topology.anyTail = std::any_of(forceField.tailCorrections.begin(), forceField.tailCorrections.end(),
                                 [](bool b) { return b; });
  topology.anyShift = std::any_of(forceField.shiftPotentials.begin(), forceField.shiftPotentials.end(),
                                  [](bool b) { return b; });
  topology.allShift = !forceField.shiftPotentials.empty() &&
                      std::all_of(forceField.shiftPotentials.begin(), forceField.shiftPotentials.end(),
                                  [](bool b) { return b; });
  if (topology.anyShift && !topology.allShift)
  {
    topology.warnings.push_back("only some pair potentials are shifted in RASPA; LAMMPS pair_modify shift is global");
  }
  {
    const double3 widths = simulationBox.perpendicularWidths();
    const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z});
    const double largestCutOff = std::max({topology.cutOffVDW, topology.cutOffFrameworkVDW, topology.cutOffCoulomb});
    if (largestCutOff > halfWidth)
    {
      topology.warnings.push_back(std::format(
          "cut-off {:.3g} A exceeds half the smallest perpendicular box width ({:.3g} A): LAMMPS sums over all "
          "periodic images (including a molecule's own images) whereas RASPA uses the minimum image and unwrapped "
          "intramolecular distances; energies will differ unless the box is enlarged",
          largestCutOff, halfWidth));
    }
  }
  topology.hasFramework = framework.has_value();

  // ---- pair coefficients ------------------------------------------------------------------------------
  for (std::size_t i = 0; i < forceField.numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = i; j < forceField.numberOfPseudoAtoms; ++j)
    {
      PairEntry entry{i + 1, j + 1, pairTerm(forceField, i, j), "", forceField.cutOffVDW(i, j)};
      if (entry.term.style == "table")
      {
        entry.tableKeyword = std::format("P{}_{}", i + 1, j + 1);
        topology.tables.emplace_back(
            entry.tableKeyword,
            // (to the cut-off of the pair: a framework-molecule pair with its own cut-off was tabulated to that of
            // the molecules)
            pairTableBody(forceField, i, j, entry.cutOff, entry.tableKeyword, topology.options.grid));
      }
      topology.pairs.push_back(std::move(entry));
    }
  }

  // ---- atoms: wrapping helper -------------------------------------------------------------------------
  // The LAMMPS box is the canonical cell of the lengths and angles (a along x, b in the xy-plane): a rotated cell
  // (SimulationBox::rotated) carries its positions and velocities rotated into it, R = H_lammps H^-1; they were
  // written as they were, in a box turned against them.
  const double3x3 rotation =
      simulationBox.rotated()
          ? double3x3::fromCellParameters(simulationBox.lengthA, simulationBox.lengthB, simulationBox.lengthC,
                                          simulationBox.angleAlpha, simulationBox.angleBeta, simulationBox.angleGamma) *
                simulationBox.inverseCell
          : double3x3::identity();
  auto makeAtom = [&](const Atom &atom, std::size_t id, std::size_t molecule, double3 velocity)
  {
    AtomEntry entry{};
    entry.id = id;
    entry.molecule = molecule;
    entry.type = static_cast<std::size_t>(atom.type) + 1;
    entry.charge = atom.charge;
    const double3 s = simulationBox.inverseCell * atom.position;
    const int3 image{static_cast<std::int32_t>(std::floor(s.x)), static_cast<std::int32_t>(std::floor(s.y)),
                     static_cast<std::int32_t>(std::floor(s.z))};
    const double3 shift = simulationBox.cell * double3{static_cast<double>(image.x), static_cast<double>(image.y),
                                                       static_cast<double>(image.z)};
    entry.position = (rotation * (atom.position - shift)) * toAngstrom;
    entry.image = image;
    entry.velocity = (rotation * velocity) * toAngstromPerFemtosecond;
    return entry;
  };

  std::size_t moleculeId = 0;

  // ---- framework --------------------------------------------------------------------------------------
  const std::size_t numberOfFrameworkAtoms = framework.has_value() ? framework->atoms.size() : 0uz;
  if (framework.has_value() && numberOfFrameworkAtoms > 0)
  {
    ++moleculeId;
    std::vector<std::size_t> fragmentOfAtom(numberOfFrameworkAtoms, 0);
    std::vector<bool> fixedAtom(numberOfFrameworkAtoms, framework->rigid);
    // the rigid group of an atom by its rank among the rigid groups (the order of 'frameworkGroupData')
    std::vector<const FrameworkGroup*> rigidGroupOfAtom(numberOfFrameworkAtoms, nullptr);
    std::vector<std::size_t> rigidRankOfAtom(numberOfFrameworkAtoms, 0);
    std::size_t rigidRank = 0;
    for (const FrameworkGroup& group : framework->groups)
    {
      if (!group.isRigidBody()) continue;
      for (std::size_t a : group.atoms)
      {
        if (a >= numberOfFrameworkAtoms) continue;
        rigidGroupOfAtom[a] = &group;
        rigidRankOfAtom[a] = rigidRank;
      }
      ++rigidRank;
    }
    if (!framework->groups.empty())
    {
      std::fill(fixedAtom.begin(), fixedAtom.end(), false);
      for (const FrameworkGroup &group : framework->groups)
      {
        if (group.type == FrameworkGroupType::Fixed)
        {
          for (std::size_t a : group.atoms) fixedAtom[a] = true;
        }
        else if (group.type == FrameworkGroupType::Rigid && group.atoms.size() >= 2)
        {
          const std::size_t fragment = ++topology.numberOfFragments;
          for (std::size_t a : group.atoms) fragmentOfAtom[a] = fragment;
        }
      }
    }
    for (std::size_t a = 0; a < numberOfFrameworkAtoms && a < atomData.size(); ++a)
    {
      double3 velocity = (a < atomDynamics.size()) ? atomDynamics[a].velocity : double3{};
      if (rigidGroupOfAtom[a] != nullptr && rigidRankOfAtom[a] < frameworkGroupData.size())
      {
        const GroupState& state = frameworkGroupData[rigidRankOfAtom[a]];
        velocity = bodyVelocity(state.velocity, state.orientation, state.orientationMomentum,
                                state.centerOfMassPosition, rigidGroupOfAtom[a]->inverseInertiaVector,
                                atomData[a].position);
      }
      AtomEntry entry = makeAtom(atomData[a], lammpsId(a), moleculeId, velocity);
      entry.fragment = fragmentOfAtom[a];
      entry.fixed = fixedAtom[a];
      if (entry.fixed) topology.hasFixedAtoms = true;
      topology.atoms.push_back(entry);
    }
    if (!framework->rigid || !framework->intraMolecularPotentials.bonds.empty())
    {
      addBondedTerms(
          topology, tables, framework->intraMolecularPotentials, [&](std::size_t local) { return lammpsId(local); },
          "framework", true);
    }
    // The pairs inside a rigid group of the framework have no interaction in RASPA (the group holds them at a fixed
    // distance), as those inside a rigid fragment of a molecule. The group is exported as a rigid body, which
    // excludes nothing: LAMMPS computes those pairs, but for the ones within two of the exported bonds. That was
    // said of the fragments of a component and not of the groups of a framework.
    {
      std::vector<std::size_t> rigidGroupOf(numberOfFrameworkAtoms, std::numeric_limits<std::size_t>::max());
      std::size_t pairsInsideGroups = 0;
      bool charged = false;
      for (std::size_t g = 0; g < framework->groups.size(); ++g)
      {
        const FrameworkGroup &group = framework->groups[g];
        if (!group.isRigidBody() || group.atoms.size() < 2) continue;
        pairsInsideGroups += group.atoms.size() * (group.atoms.size() - 1) / 2;
        for (std::size_t a : group.atoms)
        {
          if (a >= numberOfFrameworkAtoms) continue;
          rigidGroupOf[a] = g;
          charged = charged || (a < atomData.size() && std::abs(atomData[a].charge) > 0.0);
        }
      }
      if (pairsInsideGroups > 0)
      {
        // the pairs of one group that special_bonds does exclude: bonded, or bonded to one and the same atom
        std::vector<std::vector<std::size_t>> bondedTo(numberOfFrameworkAtoms);
        std::set<std::array<std::size_t, 2>> excludedByBonds{};
        const auto sameGroup = [&](std::size_t a, std::size_t b)
        { return a != b && rigidGroupOf[a] != std::numeric_limits<std::size_t>::max() && rigidGroupOf[a] == rigidGroupOf[b]; };
        for (const BondPotential &bond : framework->intraMolecularPotentials.bonds)
        {
          const std::size_t a = bond.identifiers[0];
          const std::size_t b = bond.identifiers[1];
          if (a >= numberOfFrameworkAtoms || b >= numberOfFrameworkAtoms) continue;
          bondedTo[a].push_back(b);
          bondedTo[b].push_back(a);
          if (sameGroup(a, b)) excludedByBonds.insert({std::min(a, b), std::max(a, b)});
        }
        for (const std::vector<std::size_t> &neighbours : bondedTo)
        {
          for (std::size_t i = 0; i < neighbours.size(); ++i)
          {
            for (std::size_t j = i + 1; j < neighbours.size(); ++j)
            {
              if (sameGroup(neighbours[i], neighbours[j]))
              {
                excludedByBonds.insert({std::min(neighbours[i], neighbours[j]), std::max(neighbours[i], neighbours[j])});
              }
            }
          }
        }
        const std::size_t computed = pairsInsideGroups - std::min(pairsInsideGroups, excludedByBonds.size());
        if (computed > 0)
        {
          topology.warnings.push_back(std::format(
              "framework: {} pairs inside the rigid groups of the framework are excluded in RASPA (same rigid "
              "group) but will be computed by LAMMPS{}",
              computed, charged && forceField.useCharge ? " (VDW and Coulomb)" : ""));
        }
      }
    }
    topology.groups.push_back({"framework", moleculeId, moleculeId, false,
                               !framework->intraMolecularPotentials.bonds.empty()});
  }

  // ---- molecules --------------------------------------------------------------------------------------
  // atomData holds the framework first, then the components in order, each molecule contiguous.
  std::size_t cursor = numberOfFrameworkAtoms;
  std::size_t moleculeDataOffset = 0;
  // the states of the rigid fragments of the semi-flexible molecules, in the order of the molecules (the fractional
  // ones included; see System::initializeGroupData)
  std::size_t groupCursor = 0;
  std::vector<ComponentSpecial> specials{};
  std::vector<std::pair<std::size_t, std::size_t>> exportedMolecules{};  // component index, first storage index
  // the LAMMPS atom id of every atom of the molecule span (0: not exported); the polymer overlay refers to these
  std::vector<std::size_t> lammpsIdOfMoleculeAtom(atomData.size() - std::min(numberOfFrameworkAtoms, atomData.size()), 0);
  for (std::size_t c = 0; c < components.size(); ++c)
  {
    const Component &component = components[c];
    const std::size_t atomsPerMolecule = component.atoms.size();
    const std::size_t integerMolecules = (c < numberOfIntegerMoleculesPerComponent.size())
                                             ? numberOfIntegerMoleculesPerComponent[c]
                                             : 0uz;

    // rigid-body fragments of the template
    std::vector<std::size_t> fragmentIndexOfAtom(atomsPerMolecule, std::numeric_limits<std::size_t>::max());
    std::size_t fragmentsPerMolecule = 0;
    std::vector<const Fragment*> rigidFragments{};  // the rigid fragments of a semi-flexible molecule by their rank
    if (component.rigid && atomsPerMolecule >= 2)
    {
      std::fill(fragmentIndexOfAtom.begin(), fragmentIndexOfAtom.end(), 0uz);
      fragmentsPerMolecule = 1;
    }
    else
    {
      for (const Fragment &fragment : component.fragmentGraph.fragments)
      {
        if (fragment.atoms.size() < 2) continue;
        rigidFragments.push_back(&fragment);
        for (std::size_t a : fragment.atoms)
        {
          if (a < atomsPerMolecule) fragmentIndexOfAtom[a] = fragmentsPerMolecule;
        }
        ++fragmentsPerMolecule;
      }
    }

    // The molecules of the component in storage order: the fractional (CFCMC) molecules come first, the whole
    // ones after them; only the whole ones are exported. The molecule id of an atom is global (counted over all
    // components), so a molecule is delimited by it but numbered here by its place in the component.
    std::size_t moleculesOfComponent = 0;
    for (std::size_t a = cursor; a < atomData.size() && atomData[a].componentId == c; ++a)
    {
      if (a == cursor || atomData[a].moleculeId != atomData[a - 1].moleculeId) ++moleculesOfComponent;
    }
    const std::size_t fractionalMolecules =
        moleculesOfComponent > integerMolecules ? moleculesOfComponent - integerMolecules : 0uz;

    const std::size_t firstMolecule = moleculeId + 1;
    std::size_t moleculesSeen = 0;
    while (cursor < atomData.size() && atomData[cursor].componentId == c)
    {
      // one molecule: consecutive atoms with the same molecule id
      const std::uint32_t globalMolecule = atomData[cursor].moleculeId;
      std::size_t end = cursor;
      while (end < atomData.size() && atomData[end].componentId == c && atomData[end].moleculeId == globalMolecule)
      {
        ++end;
      }
      const std::size_t localMolecule = moleculesSeen++;
      if (localMolecule >= fractionalMolecules && (end - cursor) == atomsPerMolecule)
      {
        ++moleculeId;
        exportedMolecules.emplace_back(c, cursor);
        const std::size_t fragmentBase = topology.numberOfFragments;
        topology.numberOfFragments += fragmentsPerMolecule;
        const std::size_t moleculeIndex = moleculeDataOffset + localMolecule;
        // The lever arm of a rigid fragment is taken about its centre of mass in the current atom positions, not
        // the one stored in its state: Monte Carlo moves update the atoms only, so after a hybrid MC or smart MC
        // move the stored state lags behind them and r - R_stored was no lever arm at all (in molecular dynamics
        // the two agree).
        std::vector<double3> fragmentCenters{};
        if (component.isSemiFlexible() && groupCursor + rigidFragments.size() <= groupData.size())
        {
          const std::span<const Atom> moleculeAtoms = atomData.subspan(cursor, end - cursor);
          fragmentCenters.reserve(rigidFragments.size());
          for (const Fragment *fragment : rigidFragments)
          {
            fragmentCenters.push_back(fragment->deriveState(moleculeAtoms).centerOfMassPosition);
          }
        }
        for (std::size_t a = cursor; a < end; ++a)
        {
          const std::size_t local = a - cursor;
          double3 velocity{};
          if (component.rigid && moleculeIndex < moleculeData.size())
          {
            const Molecule& molecule = moleculeData[moleculeIndex];
            velocity = bodyVelocity(molecule.velocity, molecule.orientation, molecule.orientationMomentum,
                                    molecule.centerOfMassPosition, component.inverseInertiaVector,
                                    atomData[a].position);
          }
          else if (component.isSemiFlexible() && fragmentIndexOfAtom[local] < fragmentCenters.size())
          {
            const GroupState& state = groupData[groupCursor + fragmentIndexOfAtom[local]];
            velocity = bodyVelocity(state.velocity, state.orientation, state.orientationMomentum,
                                    fragmentCenters[fragmentIndexOfAtom[local]],
                                    rigidFragments[fragmentIndexOfAtom[local]]->inverseInertiaVector,
                                    atomData[a].position);
          }
          else if (a < atomDynamics.size())
          {
            velocity = atomDynamics[a].velocity;
          }
          AtomEntry entry = makeAtom(atomData[a], lammpsId(a), moleculeId, velocity);
          lammpsIdOfMoleculeAtom[a - numberOfFrameworkAtoms] = lammpsId(a);
          if (fragmentIndexOfAtom[local] != std::numeric_limits<std::size_t>::max())
          {
            entry.fragment = fragmentBase + fragmentIndexOfAtom[local] + 1;
          }
          topology.atoms.push_back(entry);
        }
        if (!component.rigid)
        {
          addBondedTerms(
              topology, tables, component.intraMolecularPotentials,
              [&](std::size_t local) { return lammpsId(cursor + local); }, component.name, moleculeId == firstMolecule);
        }
      }
      else if (localMolecule < fractionalMolecules)
      {
        // fractional (CFCMC) molecule: not part of the exported system
      }
      else
      {
        topology.warnings.push_back(std::format("{}: molecule {} has {} atoms instead of {}; skipped",
                                                component.name, localMolecule, end - cursor, atomsPerMolecule));
      }
      if (component.isSemiFlexible()) groupCursor += component.numberOfRigidFragments();
      cursor = end;
    }
    moleculeDataOffset += moleculesSeen;
    if (moleculeId >= firstMolecule)
    {
      topology.groups.push_back({sanitize(component.name), firstMolecule, moleculeId, component.rigid,
                                 !component.intraMolecularPotentials.bonds.empty()});
    }
    // A component without an exported molecule (a species that is not in the box now, a probe, one with its
    // fractional molecule only) has no pair in LAMMPS. It was analysed like the others: its factors stood for those
    // of the system where it came first, a factor of its own that differs sent the Van der Waals pairs of the
    // exported molecules to the list, and its warnings were written. It keeps its place in 'specials', which is
    // indexed by the component, as a component that is not there.
    specials.push_back(moleculeId >= firstMolecule
                           ? analyseSpecial(component, topology.useCharge, topology.warnings)
                           : ComponentSpecial{});
  }
  if (cursor < atomData.size())
  {
    topology.warnings.push_back(std::format("{} atoms after the last component were not exported",
                                            atomData.size() - cursor));
  }

  // ---- polymer overlay --------------------------------------------------------------------------------
  if (polymerLinks != nullptr && polymerLinks->derivedValid && !polymerLinks->empty())
  {
    mergePolymerOverlay(topology, tables, *polymerLinks, lammpsIdOfMoleculeAtom);
  }

  // ---- special_bonds ----------------------------------------------------------------------------------
  {
    // A flexible framework with bonds has 1-2, 1-3 and 1-4 pairs of its own, with its own 1-4 scalings (those of
    // the framework definition). Only the components were looked at: a framework exported alone got no
    // special_bonds line, which is 'lj/coul 0 0 0' in LAMMPS and switched its 1-4 interactions off whatever their
    // scaling, and next to a flexible adsorbate the 1-4 factors of the adsorbate were applied to the 1-4 pairs of
    // the framework. The framework now takes part like a component: the pattern of RASPA for it is 1-2 and 1-3
    // excluded and 1-4 scaled, and when its factors are not those of the components the 1-4 pairs are listed.
    ComponentSpecial frameworkSpecial{};
    // The 1-4 pairs of the framework that interact, as storage indices (a pair inside a fixed or rigid group of the
    // framework has no interaction in RASPA, nor has one the framework excludes for another reason), and whether
    // their Van der Waals pair is that of the 1-4 table of the force field. It is whenever the force field has
    // such a table, for a framework that keeps its pairs implicitly (from 128 atoms on) and for the explicit pair
    // list of a smaller one alike: the parameters that list stores are those of the regular table, but the pairs
    // are evaluated through the force field, with the 1-4 table for a 1-4 pair
    // (Interactions::forEachFrameworkPair).
    std::vector<std::array<std::size_t, 2>> frameworkPairs14{};
    bool framework14Table = false;
    if (framework.has_value() && !framework->rigid && !framework->intraMolecularPotentials.bonds.empty())
    {
      frameworkSpecial.present = true;
      frameworkSpecial.vdw14 = framework->intra14VanDerWaalsScaling;
      frameworkSpecial.coul14 = framework->intra14ChargeChargeScaling;
      framework14Table = forceField.hasPair14Parameters();
      for (const std::array<std::size_t, 2> &pair : IntraMolecularExclusions::pairs14(framework->connectivityTable))
      {
        if (pair[0] >= numberOfFrameworkAtoms || pair[1] >= numberOfFrameworkAtoms || pair[0] >= atomData.size() ||
            pair[1] >= atomData.size())
        {
          continue;
        }
        if (framework->isInsideFixedOrRigidGroup(pair)) continue;
        if (framework->usesImplicitPairs() &&
            framework->intraMolecularPotentials.exclusions.isExcluded(pair[0], pair[1]))
        {
          continue;
        }
        frameworkPairs14.push_back(pair);
      }
      // A 1-4 pair with pair parameters of its own is no scaling of the regular pair, which is all special_bonds
      // can do: such a framework was taken for a standard one, and its 1-4 pairs were the regular Lennard-Jones
      // pair times the 1-4 factor, not the pair of the 1-4 table. They are listed, like those of a component.
      if (framework14Table && frameworkSpecial.vdw14 != 0.0 && !frameworkPairs14.empty())
      {
        frameworkSpecial.standard = false;
      }
      // (what its factors scale, as for a component: the 1-4 pairs that interact, and those of two charges)
      frameworkSpecial.has14VDW = !frameworkPairs14.empty();
      frameworkSpecial.has14Coulomb =
          topology.useCharge &&
          std::ranges::any_of(frameworkPairs14, [&](const std::array<std::size_t, 2> &pair)
                              { return std::abs(atomData[pair[0]].charge) > 0.0 && std::abs(atomData[pair[1]].charge) > 0.0; });
      if (!framework->excludeIntra12Interactions || !framework->excludeIntra13Interactions)
      {
        topology.warnings.push_back(
            "framework: the 1-2 or 1-3 pairs of the framework are not excluded in RASPA; special_bonds excludes "
            "them in LAMMPS");
      }
    }

    // The pairs whose treatment the polymer bonds changed, each with the treatment it has now (the entries of a
    // pair come in the order of the reactions: the last one stands). The 1-4 pairs across a polymer bond are not
    // among those of the components, so with special_bonds lj at zero they had no Van der Waals interaction at
    // all; and a 1-4 pair of a monomer that a reaction excluded or released was still listed with its old
    // scaling. The atoms of the overlay are indexed in the molecule span.
    std::map<std::array<std::uint32_t, 2>, const PolymerLinkTable::PairCorrection *> polymerPairs{};
    const bool polymerOverlay =
        polymerLinks != nullptr && polymerLinks->derivedValid && !polymerLinks->empty();
    if (polymerOverlay)
    {
      for (const PolymerLinkTable::PairCorrection &correction : polymerLinks->pairCorrections)
      {
        polymerPairs[correction.atoms] = &correction;
      }
    }

    // Every pair of two molecule atoms that the polymer bonds are part of the treatment of, with what RASPA
    // computes for it: 'visit' is given the storage indices of the two atoms, the factors of the Van der Waals and
    // the Coulomb pair (nought for a pair that is excluded), whether the pair is that of the 1-4 table, the number
    // of exported bonds between the atoms and the owner of the pair. The number of pairs that RASPA scales or
    // excludes and that are beyond three exported bonds is returned.
    const auto forEachPairOfThePolymerOverlay = [&](const auto &visit) -> std::size_t
    {
      // With polymer bonds the pairs that LAMMPS takes for 1-2, 1-3 and 1-4 pairs are those within three bonds
      // of the bond list it is given, the polymer bonds included and the broken ones left out, and with
      // special_bonds lj at zero it computes none of them. So every pair within three exported bonds is listed
      // with what RASPA computes for it, and no other pair is:
      //  - a pair whose treatment a reaction changed has the treatment of its last entry in the polymer table:
      //    excluded, scaled, or in full;
      //  - any other pair of one molecule has the treatment of its component (only the pairs three bonds apart
      //    are looked at: a nearer one is excluded there);
      //  - any other pair of two molecules, three bonds apart through a polymer bond, is an ordinary pair in
      //    full.
      // Only the 1-4 pairs of the components and the pairs the polymer table scales were listed. The table has
      // no entry for a pair whose treatment a reaction did not change, so with 1-4 scalings of one the 1-4 pairs
      // across a polymer bond (in full before the bond and after it) were in no list and lost their Van der
      // Waals interaction; so did a pair of a monomer that a reaction released to a full 1-4 pair. And a 1-4
      // pair of a monomer that a broken bond moved beyond three bonds, in full before and after, was still
      // listed, on top of the full pair that LAMMPS computes for it.
      // The atoms are indexed in the molecule span, as in the polymer table.
      const std::size_t numberOfMoleculeAtoms = lammpsIdOfMoleculeAtom.size();
      const std::uint32_t none = std::numeric_limits<std::uint32_t>::max();
      std::unordered_map<std::size_t, std::uint32_t> moleculeAtomOfId{};
      for (std::size_t i = 0; i < numberOfMoleculeAtoms; ++i)
      {
        if (lammpsIdOfMoleculeAtom[i] != 0) moleculeAtomOfId.emplace(lammpsIdOfMoleculeAtom[i], static_cast<std::uint32_t>(i));
      }
      std::vector<std::uint32_t> exportedMoleculeOf(numberOfMoleculeAtoms, none);
      for (std::size_t m = 0; m < exportedMolecules.size(); ++m)
      {
        const auto &[c, firstAtom] = exportedMolecules[m];
        for (std::size_t local = 0; local < components[c].atoms.size(); ++local)
        {
          const std::size_t index = firstAtom + local - numberOfFrameworkAtoms;
          if (index < numberOfMoleculeAtoms) exportedMoleculeOf[index] = static_cast<std::uint32_t>(m);
        }
      }
      std::vector<std::vector<std::uint32_t>> bondedTo(numberOfMoleculeAtoms);
      for (const BondedEntry &bond : topology.bondList)
      {
        const auto a = moleculeAtomOfId.find(bond.atoms[0]);
        const auto b = moleculeAtomOfId.find(bond.atoms[1]);
        if (a == moleculeAtomOfId.end() || b == moleculeAtomOfId.end()) continue;  // a bond of the framework
        bondedTo[a->second].push_back(b->second);
        bondedTo[b->second].push_back(a->second);
      }

      std::size_t beyondTheBonds = 0;
      for (std::uint32_t u = 0; u < numberOfMoleculeAtoms; ++u)
      {
        // the atoms within three exported bonds of 'u', with their number of bonds
        std::map<std::uint32_t, std::size_t> bondsTo{{u, 0uz}};
        std::vector<std::uint32_t> frontier{u};
        for (std::size_t depth = 1; depth <= 3 && !frontier.empty(); ++depth)
        {
          std::vector<std::uint32_t> next{};
          for (std::uint32_t atom : frontier)
          {
            for (std::uint32_t neighbour : bondedTo[atom])
            {
              if (bondsTo.try_emplace(neighbour, depth).second) next.push_back(neighbour);
            }
          }
          frontier = std::move(next);
        }

        // the pairs of 'u' that the polymer table has (each pair once, at its first atom)
        for (auto it = polymerPairs.lower_bound({u, 0u}); it != polymerPairs.end() && it->first[0] == u; ++it)
        {
          const std::uint32_t v = it->first[1];
          const PolymerLinkTable::PairCorrection &correction = *it->second;
          if (v >= numberOfMoleculeAtoms) continue;
          // (an atom of a molecule that is not exported, a fractional one, has no id)
          if (lammpsIdOfMoleculeAtom[u] == 0 || lammpsIdOfMoleculeAtom[v] == 0) continue;
          if (!bondsTo.contains(v))
          {
            // LAMMPS computes this pair in full (bonds that are not exported, those of a rigid molecule, are
            // not there to count along)
            if (correction.wanted != PolymerLinkTable::PairState::Full) ++beyondTheBonds;
            continue;
          }
          if (correction.wanted == PolymerLinkTable::PairState::Excluded)
          {
            visit(numberOfFrameworkAtoms + u, numberOfFrameworkAtoms + v, 0.0, 0.0, false, bondsTo.at(v),
                  std::string("polymer overlay"));
            continue;
          }
          const bool scaled = correction.wanted == PolymerLinkTable::PairState::Scaled;
          visit(numberOfFrameworkAtoms + u, numberOfFrameworkAtoms + v,
                scaled ? correction.wantedScaling.scalingVDW : 1.0,
                scaled ? correction.wantedScaling.scalingCoulomb : 1.0, scaled && correction.wantedScaling.pair14,
                bondsTo.at(v), std::string("polymer overlay"));
        }

        // the other pairs three bonds apart
        for (const auto &[v, bonds] : bondsTo)
        {
          if (bonds != 3 || v <= u || polymerPairs.contains({u, v})) continue;
          if (exportedMoleculeOf[u] == none || exportedMoleculeOf[v] == none) continue;
          if (exportedMoleculeOf[u] != exportedMoleculeOf[v])
          {
            visit(numberOfFrameworkAtoms + u, numberOfFrameworkAtoms + v, 1.0, 1.0, false, 3uz,
                  std::string("polymer overlay"));
            continue;
          }
          const auto &[c, firstAtom] = exportedMolecules[exportedMoleculeOf[u]];
          const Component &component = components[c];
          if (component.rigid) continue;
          const std::size_t localU = numberOfFrameworkAtoms + u - firstAtom;
          const std::size_t localV = numberOfFrameworkAtoms + v - firstAtom;
          const IntraMolecularExclusions &exclusions = component.intraMolecularPotentials.exclusions;
          if (exclusions.isExcluded(localU, localV)) continue;
          const IntraMolecularExclusions::ScaledPair scaling = exclusions.scalingOf(localU, localV);
          visit(numberOfFrameworkAtoms + u, numberOfFrameworkAtoms + v, scaling.scalingVDW, scaling.scalingCoulomb,
                scaling.pair14, 3uz, component.name);
        }
      }
      return beyondTheBonds;
    };

    // The two factors are each those of the components that have pairs for them, and are compared among those
    // only (see 'analyseSpecial'). Where no component has such a pair the factor of the first one is written, as
    // before: it scales nothing.
    std::optional<double> vdw14{}, coul14{};
    std::optional<double> unusedVDW14{}, unusedCoul14{};
    // A Coulomb factor says something only where the charges are used at all. And two Coulomb factors that differ
    // are no reason to list the Van der Waals pairs, which have one factor then: the list holds Van der Waals pairs
    // only, so that it changes nothing about the Coulomb factor that cannot be written, and the pairs were taken
    // out of 'special_bonds' for nothing. The difference is reported as before.
    bool uniform = true;
    bool uniformVDW = true;
    bool differenceReported = false;
    const auto merge = [&](const ComponentSpecial &s)
    {
      if (!s.present) return;
      topology.special.present = true;
      if (!s.standard)
      {
        uniform = false;
        uniformVDW = false;
      }
      if (!unusedVDW14.has_value())
      {
        unusedVDW14 = s.vdw14;
        unusedCoul14 = s.coul14;
      }
      bool different = false;
      if (s.has14VDW)
      {
        if (!vdw14.has_value())
          vdw14 = s.vdw14;
        else if (std::abs(*vdw14 - s.vdw14) > 1e-12)
        {
          different = true;
          uniformVDW = false;
        }
      }
      if (s.has14Coulomb && topology.useCharge)
      {
        if (!coul14.has_value())
          coul14 = s.coul14;
        else if (std::abs(*coul14 - s.coul14) > 1e-12)
          different = true;
      }
      if (different)
      {
        uniform = false;
        if (!differenceReported)
        {
          topology.warnings.push_back("components use different 1-4 scalings; special_bonds is global");
        }
        differenceReported = true;
      }
    };
    for (const ComponentSpecial &s : specials) merge(s);
    merge(frameworkSpecial);
    // The polymer bonds are in the bond list that LAMMPS reads, so that it takes the pairs three bonds apart
    // through one of them for 1-4 pairs and gives them the factors of special_bonds. Only the monomers and the
    // framework were looked at here: the pairs across a polymer bond then had the factors of the monomers whatever
    // RASPA computes for them (the regular pair where the force field has a 1-4 table, the factor of the first
    // monomer where two of them differ), and with monomers that have no 1-4 pair of their own, or none that is
    // flexible, there was no special_bonds line at all, which is 'lj/coul 0 0 0' in LAMMPS. Every pair three
    // exported bonds apart that the bonds are part of the treatment of now takes part like the pairs of a
    // component: one of the 1-4 table or of another Van der Waals factor sends the pairs to the list, and another
    // Coulomb factor, which no list can hold, is reported.
    if (polymerOverlay)
    {
      if (topology.polymerBonds > 0) topology.special.present = true;
      // (the pairs first, and then the factors: a pair that RASPA excludes has no factor to give the others, and
      // is held against the factor they have)
      struct PolymerPair
      {
        double scalingVDW, scalingCoulomb;
        bool pair14, charged;
      };
      std::vector<PolymerPair> polymerPairs14{};
      forEachPairOfThePolymerOverlay(
          [&](std::size_t atomA, std::size_t atomB, double scalingVDW, double scalingCoulomb, bool pair14,
              std::size_t bonds, const std::string &)
          {
            if (bonds != 3 || atomA >= atomData.size() || atomB >= atomData.size()) return;
            polymerPairs14.push_back({scalingVDW, scalingCoulomb, pair14,
                                      topology.useCharge && std::abs(atomData[atomA].charge) > 0.0 &&
                                          std::abs(atomData[atomB].charge) > 0.0});
          });
      if (!polymerPairs14.empty()) topology.special.present = true;
      for (const PolymerPair &pair : polymerPairs14)
      {
        if (!vdw14.has_value() && pair.scalingVDW != 0.0) vdw14 = pair.scalingVDW;
        if (!coul14.has_value() && pair.charged && pair.scalingCoulomb != 0.0) coul14 = pair.scalingCoulomb;
      }
      bool different = false;
      for (const PolymerPair &pair : polymerPairs14)
      {
        if (pair.pair14 && pair.scalingVDW != 0.0)
        {
          uniform = false;
          uniformVDW = false;
        }
        if (std::abs(vdw14.value_or(0.0) - pair.scalingVDW) > 1e-12)
        {
          different = true;
          uniformVDW = false;
        }
        if (pair.charged && std::abs(coul14.value_or(0.0) - pair.scalingCoulomb) > 1e-12) different = true;
      }
      if (different)
      {
        uniform = false;
        topology.warnings.push_back(
            "polymer overlay: the 1-4 pairs through the polymer bonds do not all have the 1-4 scalings of "
            "special_bonds, which is global; the Van der Waals pairs are listed with their own, a Coulomb factor "
            "that differs is not exported");
      }
    }
    topology.special.uniform = uniform;
    topology.special.vdw14 = vdw14.has_value() ? *vdw14 : unusedVDW14.value_or(0.0);
    topology.special.coul14 = coul14.has_value() ? *coul14 : unusedCoul14.value_or(0.0);

    if (!uniformVDW)
    {
      // 1-4 VDW pairs go into a 'pair_style list' file with their own scaling; special_bonds lj becomes 0
      topology.special.vdw14 = 0.0;
      std::set<std::string> reported{};
      // (the force-switched pairs that are listed: their number, the constant their energy in RASPA is above that
      // of the line that is written, and the smallest distance their switching starts at)
      std::size_t forceSwitchedPairs = 0;
      double forceSwitchedConstant = 0.0;
      double forceSwitchedOnset = std::numeric_limits<double>::max();
      // (the listed pairs that RASPA shifts to zero at the cut-off, and those it does not)
      std::size_t shiftedPairs = 0;
      std::size_t unshiftedPairs = 0;
      // One line of the list for the 1-4 pair of the atoms at the storage indices 'atomA' and 'atomB'. The types
      // are those the atoms have now: they were read from the definition of the component, which is not the type
      // of an atom a polymerization has retyped. A pair of types without interaction has nothing to list (it was
      // reported as a pair that cannot be listed and dropped).
      //
      // 'pair_style list' has one form for a Van der Waals pair, 'lj126': 4 eps [(sigma/r)^12 - (sigma/r)^6]. Only
      // the plain and the potential-switched Lennard-Jones form were written with it, and every other form was
      // dropped with a warning: the 12-6 form A/r^12 - B/r^6, which is the same function (eps = B^2 / (4 A),
      // sigma = (A/B)^(1/6), as for the regular pairs), and the force-switched form, which a CHARMM force field
      // gives every pair and whose 1-4 pairs, with parameters of their own, are always listed. Below the distance
      // where its switching starts that form is the Lennard-Jones pair plus a constant, so that its forces are those
      // of 'lj126' and its energy differs by a constant, which is reported with the pairs. The shifted-force forms
      // add a term linear (and quadratic) in the distance, a constant force that no form of the list has: those
      // pairs are still left out, and the warning says of which form they are.
      const auto listPair = [&](std::size_t atomA, std::size_t atomB, double scalingVDW, bool pair14,
                                const std::string &owner, double cutOff)
      {
        if (scalingVDW == 0.0) return;
        const std::size_t typeA = static_cast<std::size_t>(atomData[atomA].type);
        const std::size_t typeB = static_cast<std::size_t>(atomData[atomB].type);
        const VDWParameters &vdw = forceField.pair(typeA, typeB, pair14);
        if (vdw.type == VDWParameters::Type::None) return;
        double epsilon = vdw.parameters.x;
        double sigma = vdw.parameters.y;
        bool listed = false;
        switch (vdw.type)
        {
          case VDWParameters::Type::LennardJones:
          // (the potential-switched form is plain Lennard-Jones at the 1-4 distances)
          case VDWParameters::Type::LennardJonesSwitched:
            listed = true;
            break;
          case VDWParameters::Type::LennardJonesForceSwitched:
          {
            // C12 (r^-12 - rc^-6 r_s^-6) - C6 (r^-6 - rc^-3 r_s^-3) up to r_s, with C12 = 4 eps sigma^12 and
            // C6 = 4 eps sigma^6
            const double rc = vdw.parameters2.x;
            const double rs = vdw.parameters2.y;
            if (!(rs > 0.0) || !(rc > rs)) break;
            const double sigma3 = sigma * sigma * sigma;
            const double c6 = 4.0 * epsilon * sigma3 * sigma3;
            const double c12 = c6 * sigma3 * sigma3;
            const double rc3rs3 = 1.0 / (rc * rc * rc * rs * rs * rs);
            forceSwitchedConstant += scalingVDW * (c6 * rc3rs3 - c12 * rc3rs3 * rc3rs3) * Units::EnergyToKCalPerMol;
            forceSwitchedOnset = std::min(forceSwitchedOnset, rs);
            ++forceSwitchedPairs;
            listed = true;
            break;
          }
          case VDWParameters::Type::Potential12_6:
            // x / r^12 - y / r^6
            if (!(vdw.parameters.x > 0.0) || !(vdw.parameters.y > 0.0)) break;
            epsilon = vdw.parameters.y * vdw.parameters.y / (4.0 * vdw.parameters.x);
            sigma = std::pow(vdw.parameters.x / vdw.parameters.y, 1.0 / 6.0);
            listed = true;
            break;
          default:
            break;
        }
        if (!listed)
        {
          const std::string form = VDWParameters::nameOfType(vdw.type);
          if (reported.insert(owner + "\n" + form).second)
          {
            topology.warnings.push_back(std::format(
                "{}: a 1-4 pair of the form '{}' has no form in pair_style list (lj126 only); these pairs are dropped "
                "and have no Van der Waals interaction in LAMMPS",
                owner, form));
          }
          return;
        }
        // An intramolecular pair of RASPA is the pair of the force field times its scaling, the shift at the cut-off
        // included ('Potentials::intraMolecularVDW'): what 'pair_modify shift yes' takes off a line of the list,
        // 4 eps [(sigma/rc)^12 - (sigma/rc)^6] with the scaled epsilon, is what RASPA takes off the pair. The
        // switched forms are zero at the cut-off by themselves and carry no shift.
        {
          const double ratio = sigma / cutOff;
          const double ratio6 = ratio * ratio * ratio * ratio * ratio * ratio;
          const double offset = 4.0 * epsilon * (ratio6 * ratio6 - ratio6);
          if (offset != 0.0) ++(std::abs(vdw.shift) > 0.5 * std::abs(offset) ? shiftedPairs : unshiftedPairs);
        }
        topology.pairList.push_back(
            std::format("{} {} lj126 {} {} {}", lammpsId(atomA), lammpsId(atomB),
                        formatValue(scalingVDW * epsilon * Units::EnergyToKCalPerMol), formatValue(sigma),
                        formatValue(cutOff)));
      };

      if (!polymerOverlay)
      {
        // without polymer bonds the 1-4 pairs are those of the components
        for (const auto &[c, firstAtom] : exportedMolecules)
        {
          const Component &component = components[c];
          for (const IntraMolecularExclusions::ScaledPair &pair : specials[c].pairs14)
          {
            listPair(firstAtom + pair.atomA, firstAtom + pair.atomB, pair.scalingVDW, pair.pair14, component.name,
                     forceField.cutOffMoleculeVDW);
          }
        }
      }
      else
      {
        const std::size_t beyondTheBonds = forEachPairOfThePolymerOverlay(
            [&](std::size_t atomA, std::size_t atomB, double scalingVDW, double, bool pair14, std::size_t,
                const std::string &owner)
            { listPair(atomA, atomB, scalingVDW, pair14, owner, forceField.cutOffMoleculeVDW); });
        if (beyondTheBonds > 0)
        {
          topology.warnings.push_back(std::format(
              "polymer overlay: {} pairs that RASPA scales or excludes are more than three bonds apart in the "
              "exported bonds (those of a rigid molecule are not exported); LAMMPS computes them in full",
              beyondTheBonds));
        }
      }
      // the 1-4 pairs of the flexible framework, with the scaling of the framework and the pair of the table the
      // framework takes them from
      if (frameworkSpecial.present && frameworkSpecial.vdw14 != 0.0)
      {
        for (const std::array<std::size_t, 2> &pair : frameworkPairs14)
        {
          listPair(pair[0], pair[1], frameworkSpecial.vdw14, framework14Table, "framework",
                   forceField.cutOffFrameworkVDW);
        }
      }
      // The shift of the list is one setting for all of its lines. It was switched off whenever the force field
      // shifts its pairs, on the ground that an intramolecular pair of RASPA is not shifted; it is, so that every
      // listed pair of a shifted force field was above its energy in RASPA by the scaled shift.
      topology.listShift = shiftedPairs > 0 && shiftedPairs >= unshiftedPairs;
      if (shiftedPairs > 0 && unshiftedPairs > 0)
      {
        topology.warnings.push_back(std::format(
            "{} listed 1-4 pairs are shifted to zero at the cut-off in RASPA and {} are not; 'pair_modify shift' is "
            "one setting for all pairs of pair_style list, which is written with shift {}",
            shiftedPairs, unshiftedPairs, topology.listShift ? "yes" : "no"));
      }
      if (forceSwitchedPairs > 0)
      {
        topology.warnings.push_back(std::format(
            "{} force-switched 1-4 pairs are listed as plain Lennard-Jones pairs (lj126): their forces are those of "
            "RASPA while the pairs are closer than {} A, where the force switching starts, and the energy of RASPA "
            "is {} kcal/mol above the Van der Waals energy LAMMPS reports for them (the constants of the force "
            "switch, in total)",
            forceSwitchedPairs, formatValue(forceSwitchedOnset), formatValue(forceSwitchedConstant)));
      }
    }
  }

  return topology;
}
}  // namespace LAMMPS
