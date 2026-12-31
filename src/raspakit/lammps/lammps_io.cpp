module;

module lammps_io;

import std;

import double3;
import int3;
import component;
import atom;
import atom_dynamics;
import simulationbox;
import forcefield;
import framework;
import molecule;
import polymer_links;
import lammps_styles;
import lammps_topology;

namespace
{
using namespace LAMMPS;

std::string styleArguments(std::string_view style, const Topology &topology, std::string_view bondedClass)
{
  if (style != "table") return std::string(style);
  const TableGrid &grid = topology.options.grid;
  if (bondedClass == "bond") return std::format("table linear {}", grid.bondPoints);
  if (bondedClass == "angle") return std::format("table linear {}", grid.anglePoints);
  if (bondedClass == "dihedral") return std::format("table linear {}", grid.dihedralPoints);
  return "table";
}

/// 'bond_style harmonic', 'angle_style hybrid harmonic table linear 1801', ...
std::string styleCommand(std::string_view command, std::string_view bondedClass, const TypeTable &table,
                         const Topology &topology)
{
  const std::vector<std::string> styles = table.styles();
  if (styles.empty()) return std::format("{} none", command);
  if (styles.size() == 1) return std::format("{} {}", command, styleArguments(styles.front(), topology, bondedClass));
  std::string out = std::format("{} hybrid", command);
  for (const std::string &style : styles) out += " " + styleArguments(style, topology, bondedClass);
  return out;
}

/// The coefficient line of one type: "[style] coefficients" (style only under hybrid).
std::string coefficientLine(const Term &term, bool hybrid, const Topology &topology)
{
  std::string out{};
  if (hybrid) out += term.style;
  if (term.style == "table")
  {
    out += std::format("{}{} {}", hybrid ? " " : "", topology.options.tableFile, term.tableKeyword);
  }
  else if (!term.coefficients.empty())
  {
    out += std::format("{}{}", hybrid ? " " : "", term.coefficients);
  }
  return out;
}

void writeCoefficientSection(std::ostringstream &out, std::string_view title, const TypeTable &table,
                             const Topology &topology)
{
  if (table.empty()) return;
  std::print(out, "\n{}\n\n", title);
  const bool hybrid = table.hybrid();
  for (std::size_t i = 0; i < table.types.size(); ++i)
  {
    const Term &term = table.types[i];
    std::string line = coefficientLine(term, hybrid, topology);
    std::print(out, "{}{}{}", i + 1, line.empty() ? "" : " ", line);
    if (!term.note.empty()) std::print(out, "  # {}", term.note);
    std::print(out, "\n");
  }
}

void writeTopologySection(std::ostringstream &out, std::string_view title, std::span<const BondedEntry> entries,
                          std::size_t arity)
{
  if (entries.empty()) return;
  std::print(out, "\n{}\n\n", title);
  for (std::size_t i = 0; i < entries.size(); ++i)
  {
    std::print(out, "{} {}", i + 1, entries[i].type);
    for (std::size_t k = 0; k < arity; ++k) std::print(out, " {}", entries[i].atoms[k]);
    std::print(out, "\n");
  }
}

std::string coulombStyle(const Topology &topology, std::vector<std::string> &notes)
{
  const std::string rc = formatValue(topology.cutOffCoulomb);
  switch (topology.chargeMethod)
  {
    case ForceField::ChargeMethod::Ewald:
      return "coul/long " + rc;
    case ForceField::ChargeMethod::Coulomb:
      return "coul/cut " + rc;
    case ForceField::ChargeMethod::Wolf:
      return std::format("coul/wolf {} {}", formatValue(topology.alpha), rc);
    case ForceField::ChargeMethod::DampedShiftedForce:
      return std::format("coul/dsf {} {}", formatValue(topology.alpha), rc);
    default:
      notes.push_back("RASPA charge method has no LAMMPS pair style; coul/cut written instead");
      return "coul/cut " + rc;
  }
}

/// Whether 'pair_modify' is written with 'tail yes'. RASPA shifts a pair potential to zero at the cut-off and adds
/// its tail correction independently of one another, and a force field can have both; LAMMPS takes one of the two
/// and stops before the first step on a script with both ("Cannot have both pair_modify shift and tail set to
/// yes"), which is what was written. The shift is kept: it is in the energy of every pair, the listed 1-4 pairs
/// included, which the 'run 0' of the script is there to compare with RASPA, where the tail correction is one term
/// of the energy and of the pressure that RASPA reports by itself. What is left out is a note of the script.
bool tailCorrectionsWritten(const Topology &topology, std::vector<std::string> &notes)
{
  if (!topology.anyTail) return false;
  if (!topology.anyShift) return true;
  notes.push_back("RASPA shifts the pair potentials and adds tail corrections; LAMMPS does not take 'pair_modify "
                  "tail yes' with 'shift yes': 'shift yes' is written, and the tail corrections of RASPA to the "
                  "energy and the pressure are left out");
  return false;
}

/// lj/cut + coul/X and buck + coul/X have fused LAMMPS styles; anything else is hybrid/overlay.
std::optional<std::string> fusedPairStyle(std::string_view vdw, const Topology &topology)
{
  const std::string rvdw = formatValue(topology.cutOffVDW);
  const std::string rc = formatValue(topology.cutOffCoulomb);
  const std::string alpha = formatValue(topology.alpha);
  if (vdw == "lj/cut")
  {
    switch (topology.chargeMethod)
    {
      case ForceField::ChargeMethod::Ewald:
        return std::format("lj/cut/coul/long {} {}", rvdw, rc);
      case ForceField::ChargeMethod::Coulomb:
        return std::format("lj/cut/coul/cut {} {}", rvdw, rc);
      case ForceField::ChargeMethod::Wolf:
        return std::format("lj/cut/coul/wolf {} {} {}", alpha, rvdw, rc);
      case ForceField::ChargeMethod::DampedShiftedForce:
        return std::format("lj/cut/coul/dsf {} {} {}", alpha, rvdw, rc);
      default:
        return std::format("lj/cut/coul/cut {} {}", rvdw, rc);
    }
  }
  if (vdw == "buck")
  {
    switch (topology.chargeMethod)
    {
      case ForceField::ChargeMethod::Ewald:
        return std::format("buck/coul/long {} {}", rvdw, rc);
      case ForceField::ChargeMethod::Coulomb:
        return std::format("buck/coul/cut {} {}", rvdw, rc);
      default:
        return std::nullopt;
    }
  }
  return std::nullopt;
}

/// The pair coefficients live in the data file only under a plain pair style: under hybrid/overlay (a charged system
/// whose VDW style has no fused coul variant) every line needs its sub-style, which PairIJ Coeffs lines do not carry,
/// so they are written to the input script instead.
bool pairCoefficientsInDataFile(const Topology &topology)
{
  if (!topology.pairCoefficientsInDataFile()) return false;
  return !topology.useCharge || fusedPairStyle(topology.pairStyles().front(), topology).has_value();
}

std::string vdwStyleArguments(std::string_view style, const Topology &topology)
{
  if (style == "table") return std::format("table linear {}", topology.options.grid.pairPoints);
  return std::format("{} {}", style, formatValue(topology.cutOffVDW));
}

/// Compresses sorted ids into LAMMPS range syntax ("1:40 42 50:60").
std::string idRanges(std::vector<std::size_t> ids)
{
  std::sort(ids.begin(), ids.end());
  std::string out{};
  std::size_t i = 0;
  while (i < ids.size())
  {
    std::size_t j = i;
    while (j + 1 < ids.size() && ids[j + 1] == ids[j] + 1) ++j;
    if (!out.empty()) out += " ";
    out += (j > i) ? std::format("{}:{}", ids[i], ids[j]) : std::format("{}", ids[i]);
    i = j + 1;
  }
  return out;
}
}  // namespace

namespace LAMMPS
{
std::string writeDataFile(const Topology &topology)
{
  std::ostringstream out;
  std::print(out, "LAMMPS data file written by RASPA3 (units real, atom_style full); input script: see the companion "
                  ".in file{}{}\n\n",
             topology.options.comment.empty() ? "" : "; ", topology.options.comment);

  std::print(out, "{} atoms\n", topology.atoms.size());
  std::print(out, "{} bonds\n", topology.bondList.size());
  std::print(out, "{} angles\n", topology.angleList.size());
  std::print(out, "{} dihedrals\n", topology.dihedralList.size());
  std::print(out, "{} impropers\n\n", topology.improperList.size());

  std::print(out, "{} atom types\n", topology.masses.size());
  std::print(out, "{} bond types\n", topology.bonds.types.size());
  std::print(out, "{} angle types\n", topology.angles.types.size());
  std::print(out, "{} dihedral types\n", topology.dihedrals.types.size());
  std::print(out, "{} improper types\n\n", topology.impropers.types.size());

  std::print(out, "0.0 {} xlo xhi\n", formatValue(topology.lengths.x));
  std::print(out, "0.0 {} ylo yhi\n", formatValue(topology.lengths.y));
  std::print(out, "0.0 {} zlo zhi\n", formatValue(topology.lengths.z));
  if (topology.triclinic)
  {
    std::print(out, "{} {} {} xy xz yz\n", formatValue(topology.xy), formatValue(topology.xz),
               formatValue(topology.yz));
  }

  std::print(out, "\nMasses\n\n");
  for (std::size_t i = 0; i < topology.masses.size(); ++i)
  {
    std::print(out, "{} {}  # {}\n", i + 1, formatValue(topology.masses[i].second), topology.masses[i].first);
  }

  if (pairCoefficientsInDataFile(topology))
  {
    std::print(out, "\nPairIJ Coeffs\n\n");
    for (const PairEntry &pair : topology.pairs)
    {
      std::print(out, "{} {} {}\n", pair.i, pair.j, pair.term.coefficients);
    }
  }

  writeCoefficientSection(out, "Bond Coeffs", topology.bonds, topology);
  writeCoefficientSection(out, "Angle Coeffs", topology.angles, topology);
  writeCoefficientSection(out, "Dihedral Coeffs", topology.dihedrals, topology);
  writeCoefficientSection(out, "Improper Coeffs", topology.impropers, topology);

  std::print(out, "\nAtoms # full\n\n");
  for (const AtomEntry &atom : topology.atoms)
  {
    std::print(out, "{} {} {} {} {} {} {} {} {} {}\n", atom.id, atom.molecule, atom.type, formatValue(atom.charge),
               formatValue(atom.position.x), formatValue(atom.position.y), formatValue(atom.position.z),
               atom.image.x, atom.image.y, atom.image.z);
  }

  std::print(out, "\nVelocities\n\n");
  for (const AtomEntry &atom : topology.atoms)
  {
    std::print(out, "{} {} {} {}\n", atom.id, formatValue(atom.velocity.x), formatValue(atom.velocity.y),
               formatValue(atom.velocity.z));
  }

  writeTopologySection(out, "Bonds", topology.bondList, 2);
  writeTopologySection(out, "Angles", topology.angleList, 3);
  writeTopologySection(out, "Dihedrals", topology.dihedralList, 4);
  writeTopologySection(out, "Impropers", topology.improperList, 4);

  if (topology.numberOfFragments > 0)
  {
    std::print(out, "\nFragments\n\n");
    for (const AtomEntry &atom : topology.atoms) std::print(out, "{} {}\n", atom.id, atom.fragment);
  }

  return out.str();
}

std::string writeTableFile(const Topology &topology)
{
  if (topology.tables.empty()) return {};
  std::ostringstream out;
  std::print(out, "# Tabulated potentials written by RASPA3 for {}\n", topology.options.dataFile);
  for (const auto &[keyword, body] : topology.tables) std::print(out, "\n{}", body);
  return out.str();
}

std::string writePairListFile(const Topology &topology)
{
  if (topology.pairList.empty()) return {};
  std::ostringstream out;
  std::print(out, "# 1-4 pairs with non-uniform scaling for pair_style list (RASPA3)\n");
  for (const std::string &line : topology.pairList) std::print(out, "{}\n", line);
  return out.str();
}

std::string writeInputScript(const Topology &topology)
{
  std::ostringstream out;
  std::vector<std::string> notes = topology.warnings;
  if (topology.polymerBonds > 0 || topology.polymerOverrides > 0 || topology.polymerBrokenTerms > 0)
  {
    notes.insert(notes.begin(),
                 std::format("polymer overlay merged: {} polymer bonds (with their bends and torsions) added to the "
                             "topology, {} monomer terms carry the product parameters{}; the 1-2/1-3 exclusions and "
                             "the 1-4 scaling across the polymer bonds follow from special_bonds",
                             topology.polymerBonds, topology.polymerOverrides,
                             topology.polymerBrokenTerms > 0
                                 ? std::format(", {} monomer bonds, angles and dihedrals through broken bonds removed",
                                               topology.polymerBrokenTerms)
                                 : std::string{}));
  }

  std::print(out, "# LAMMPS input script written by RASPA3 for {}\n", topology.options.dataFile);
  std::print(out, "# Reads the exported configuration and evaluates the energy once (run 0); append your own\n");
  std::print(out, "# integrator after the '# integration' marker.\n\n");

  std::print(out, "units real\natom_style full\nboundary p p p\n\n");

  // ---- bonded styles -------------------------------------------------------------------------------
  std::print(out, "{}\n", styleCommand("bond_style", "bond", topology.bonds, topology));
  std::print(out, "{}\n", styleCommand("angle_style", "angle", topology.angles, topology));
  std::print(out, "{}\n", styleCommand("dihedral_style", "dihedral", topology.dihedrals, topology));
  std::print(out, "{}\n", styleCommand("improper_style", "improper", topology.impropers, topology));

  // ---- pair style ----------------------------------------------------------------------------------
  const std::vector<std::string> vdwStyles = topology.pairStyles();
  const bool anyZeroPair =
      std::any_of(topology.pairs.begin(), topology.pairs.end(), [](const PairEntry &p) { return p.term.style == "zero"; });
  // The 1-4 pairs that special_bonds cannot scale are in the pair list file, with 'special_bonds lj' at zero. The
  // script only said so in a note ("add 'list ...' to the pair_style"): run as it was written it computed no 1-4
  // Van der Waals interaction at all. 'pair_style list' is now a sub-style of 'hybrid/overlay', next to the
  // styles of the other pairs, with 'pair_coeff * * list' for it. (It works on the atom ids, for which the atom
  // style 'full' keeps a map, and ignores special_bonds.)
  const bool listed = !topology.pairList.empty();
  bool overlay = false;
  bool hybrid = false;
  std::string pairStyle{};
  std::string coulomb{};
  if (topology.useCharge)
  {
    coulomb = coulombStyle(topology, notes);
    std::optional<std::string> fused = (vdwStyles.size() == 1 && !anyZeroPair && !listed)
                                           ? fusedPairStyle(vdwStyles.front(), topology)
                                           : std::nullopt;
    if (fused.has_value())
    {
      pairStyle = *fused;
    }
    else
    {
      overlay = hybrid = true;
      pairStyle = "hybrid/overlay " + coulomb;
      for (const std::string &style : vdwStyles) pairStyle += " " + vdwStyleArguments(style, topology);
    }
  }
  else if (listed)
  {
    hybrid = true;
    pairStyle = "hybrid/overlay";
    for (const std::string &style : vdwStyles) pairStyle += " " + vdwStyleArguments(style, topology);
    if (anyZeroPair || vdwStyles.empty()) pairStyle += std::format(" zero {}", formatValue(topology.cutOffVDW));
  }
  else
  {
    if (vdwStyles.size() == 1 && !anyZeroPair)
    {
      pairStyle = vdwStyleArguments(vdwStyles.front(), topology);
    }
    else if (vdwStyles.empty())
    {
      pairStyle = std::format("zero {}", formatValue(topology.cutOffVDW));
    }
    else
    {
      hybrid = true;
      pairStyle = "hybrid";
      for (const std::string &style : vdwStyles) pairStyle += " " + vdwStyleArguments(style, topology);
      if (anyZeroPair) pairStyle += std::format(" zero {}", formatValue(topology.cutOffVDW));
    }
  }
  if (listed)
  {
    // (the cut-off of the style is the distance over which a listed pair is looked for, and what a line without a
    // cut-off of its own takes: every line has one, the largest of them is given)
    const double listCutOff =
        topology.hasFramework ? std::max(topology.cutOffVDW, topology.cutOffFrameworkVDW) : topology.cutOffVDW;
    pairStyle += std::format(" list {} {}", topology.options.pairListFile, formatValue(listCutOff));
  }
  std::print(out, "pair_style {}\n", pairStyle);
  if (topology.special.present)
  {
    std::print(out, "special_bonds lj 0.0 0.0 {} coul 0.0 0.0 {}\n", formatValue(topology.special.vdw14),
               formatValue(topology.special.coul14));
  }
  if (listed)
  {
    notes.push_back("the 1-4 VDW pairs that special_bonds cannot scale are computed by the sub-style 'list' of the "
                    "pair_style, from the file " + topology.options.pairListFile + " (special_bonds lj is zero)");
  }
  if (topology.hasFramework && std::abs(topology.cutOffFrameworkVDW - topology.cutOffVDW) > 1e-10)
  {
    notes.push_back(std::format("RASPA uses a framework-molecule VDW cut-off of {} A; LAMMPS uses one cut-off ({})",
                                formatValue(topology.cutOffFrameworkVDW), formatValue(topology.cutOffVDW)));
  }

  // ---- data file -----------------------------------------------------------------------------------
  std::print(out, "\n");
  if (topology.numberOfFragments > 0)
  {
    std::print(out, "fix fragments all property/atom i_fragment\n");
    std::print(out, "read_data {} fix fragments NULL Fragments\n", topology.options.dataFile);
  }
  else
  {
    std::print(out, "read_data {}\n", topology.options.dataFile);
  }

  // the zero style has no coefficients, but LAMMPS wants every pair set ("All pair coeffs are not set")
  if (pairStyle.starts_with("zero "))
  {
    std::print(out, "\npair_coeff * *\n");
  }

  // ---- pair coefficients (when not in the data file) -----------------------------------------------
  if (!pairCoefficientsInDataFile(topology))
  {
    std::print(out, "\n");
    if (overlay)
    {
      std::print(out, "pair_coeff * * {}\n", coulomb.substr(0, coulomb.find(' ')));
    }
    for (const PairEntry &pair : topology.pairs)
    {
      if (pair.term.style == "zero")
      {
        if (hybrid && !overlay) std::print(out, "pair_coeff {} {} zero\n", pair.i, pair.j);
        continue;
      }
      std::string line = std::format("pair_coeff {} {}", pair.i, pair.j);
      if (hybrid) line += " " + pair.term.style;
      if (pair.term.style == "table")
      {
        line += std::format(" {} {} {}", topology.options.tableFile, pair.tableKeyword,
                            formatValue(pair.cutOff));
      }
      else
      {
        line += " " + pair.term.coefficients;
      }
      if (!pair.term.note.empty()) line += "  # " + pair.term.note;
      std::print(out, "{}\n", line);
    }
    if (listed) std::print(out, "pair_coeff * * list\n");
  }
  {
    // The mixing rule is informative only (every pair is written explicitly), but it lets a reader recover it.
    const char *mix = topology.mixingRule == ForceField::MixingRule::Lorentz_Berthelot ? "arithmetic"
                      : topology.mixingRule == ForceField::MixingRule::SixthPower     ? "sixthpower"
                                                                                       : "geometric";
    // ('tail yes' and 'shift yes' are never written together: 'tailCorrectionsWritten')
    const bool tail = tailCorrectionsWritten(topology, notes);
    std::print(out, "pair_modify mix {}{}{}\n", mix, tail ? " tail yes" : "", topology.anyShift ? " shift yes" : "");
    // The line above is for every sub-style, the list included. An intramolecular pair of RASPA is shifted as a
    // pair between molecules is, so the list is left with that setting where its pairs are shifted in RASPA; the
    // shift was switched off for it whenever the force field shifts, which left every listed pair without the
    // scaled shift that RASPA takes off it. Only a list whose pairs differ from the others is given a line.
    if (listed && topology.listShift != topology.anyShift)
    {
      std::print(out, "pair_modify pair list shift {}\n", topology.listShift ? "yes" : "no");
    }
  }
  if (topology.useCharge && topology.chargeMethod == ForceField::ChargeMethod::Ewald)
  {
    std::print(out, "kspace_style ewald {:.1e}\n", topology.ewaldPrecision);
  }

  // ---- class2 cross coefficients ---------------------------------------------------------------------
  auto writeExtras = [&](std::string_view command, const TypeTable &table, std::span<const std::string_view> keys)
  {
    for (std::size_t i = 0; i < table.types.size(); ++i)
    {
      const Term &term = table.types[i];
      if (term.extra.empty()) continue;
      for (std::string_view key : keys)
      {
        auto it = term.extra.find(std::string(key));
        if (it == term.extra.end()) continue;
        std::print(out, "{} {}{} {} {}\n", command, i + 1, table.hybrid() ? " class2" : "", key, it->second);
      }
    }
  };
  {
    bool any = false;
    for (const TypeTable *t : {&topology.angles, &topology.dihedrals, &topology.impropers})
    {
      any = any || std::any_of(t->types.begin(), t->types.end(), [](const Term &x) { return !x.extra.empty(); });
    }
    if (any) std::print(out, "\n# class2 cross terms\n");
    constexpr std::array<std::string_view, 2> angleKeys{"bb", "ba"};
    constexpr std::array<std::string_view, 5> dihedralKeys{"mbt", "ebt", "at", "aat", "bb13"};
    constexpr std::array<std::string_view, 1> improperKeys{"aa"};
    writeExtras("angle_coeff", topology.angles, angleKeys);
    writeExtras("dihedral_coeff", topology.dihedrals, dihedralKeys);
    writeExtras("improper_coeff", topology.impropers, improperKeys);
  }

  // ---- groups, exclusions, constraints, rigid bodies --------------------------------------------------
  std::print(out, "\n# groups\n");
  for (const MoleculeGroup &group : topology.groups)
  {
    if (group.firstMolecule == group.lastMolecule)
      std::print(out, "group {} molecule {}\n", group.name, group.firstMolecule);
    else
      std::print(out, "group {} molecule {}:{}\n", group.name, group.firstMolecule, group.lastMolecule);
  }
  for (const MoleculeGroup &group : topology.groups)
  {
    if (group.rigid)
    {
      // RASPA has no intramolecular interactions inside a rigid molecule
      std::print(out, "neigh_modify exclude molecule/intra {}\n", group.name);
    }
  }

  std::string mobile = "all";
  if (topology.hasFixedAtoms)
  {
    std::vector<std::size_t> frozenIds{};
    for (const AtomEntry &atom : topology.atoms)
    {
      if (atom.fixed) frozenIds.push_back(atom.id);
    }
    std::print(out, "\n# frozen framework atoms\n");
    std::print(out, "group frozen id {}\n", idRanges(frozenIds));
    std::print(out, "group mobile subtract all frozen\n");
    std::print(out, "neigh_modify exclude group frozen frozen\n");
    std::print(out, "velocity frozen set 0.0 0.0 0.0\n");
    std::print(out, "fix freeze frozen setforce 0.0 0.0 0.0\n");
    mobile = "mobile";
  }

  std::string integrate = mobile;
  if (topology.numberOfFragments > 0)
  {
    std::print(out, "\n# rigid bodies (RASPA rigid molecules and rigid fragments)\n");
    std::print(out, "variable inbody atom \"i_fragment > 0\"\n");
    std::print(out, "group bodies variable inbody\n");
    std::print(out, "group flexible subtract {} bodies\n", mobile);
    std::print(out, "fix bodies bodies rigid/small custom i_fragment\n");
    integrate = "flexible";
  }

  if (!topology.shakeBondTypes.empty() || !topology.shakeAngleTypes.empty())
  {
    // on the flexible atoms only: SHAKE and rigid/small must not act on the same atoms
    std::string line = std::format("fix constraints {} shake 1.0e-6 100 0", integrate);
    if (!topology.shakeBondTypes.empty())
    {
      line += " b";
      for (std::size_t t : topology.shakeBondTypes) line += std::format(" {}", t);
    }
    if (!topology.shakeAngleTypes.empty())
    {
      line += " a";
      for (std::size_t t : topology.shakeAngleTypes) line += std::format(" {}", t);
    }
    std::print(out, "\n# fixed bond lengths / bend angles of RASPA\n{}\n", line);
  }

  // ---- diagnostics and run --------------------------------------------------------------------------
  if (!notes.empty())
  {
    std::print(out, "\n# notes from the RASPA export:\n");
    for (const std::string &note : notes) std::print(out, "#   {}\n", note);
  }
  std::print(out, "\nthermo_style custom step temp pe ebond eangle edihed eimp evdwl ecoul elong etail press\n");
  std::print(out, "thermo_modify format float %.10g\n");
  std::print(out, "thermo 1\n");
  std::print(out, "run 0\n");
  std::print(out, "\n# integration (example)\n");
  std::print(out, "# timestep 1.0\n");
  std::print(out, "# fix integrate {} nvt temp 300.0 300.0 100.0\n", integrate);
  std::print(out, "# run 100000\n");

  return out.str();
}

ExportFiles exportSystem(std::span<const Component> components, std::span<const Atom> atomData,
                         std::span<const std::uint32_t> atomTags, std::span<const AtomDynamics> atomDynamics,
                         std::span<const Molecule> moleculeData, const SimulationBox& simulationBox,
                         const ForceField& forceField,
                         std::span<const std::size_t> numberOfIntegerMoleculesPerComponent,
                         const std::optional<Framework>& framework, ExportOptions options,
                         const PolymerLinkTable* polymerLinks, std::span<const GroupState> groupData,
                         std::span<const GroupState> frameworkGroupData)
{
  Topology topology =
      buildTopology(components, atomData, atomTags, atomDynamics, moleculeData, simulationBox, forceField,
                    numberOfIntegerMoleculesPerComponent, framework, std::move(options), polymerLinks, groupData,
                    frameworkGroupData);
  ExportFiles files{};
  files.data = writeDataFile(topology);
  files.input = writeInputScript(topology);
  files.table = writeTableFile(topology);
  files.pairList = writePairListFile(topology);
  files.warnings = topology.warnings;
  // (the note of the input script on a charge method without a pair style is a warning of the export as well)
  if (topology.useCharge) coulombStyle(topology, files.warnings);
  // (and so is its note on the tail corrections that are not written next to a shift)
  tailCorrectionsWritten(topology, files.warnings);
  return files;
}
}  // namespace LAMMPS

std::string IO::WriteLAMMPSDataFile(std::span<const Component> components, std::span<const Atom> atomData,
                                    std::span<const std::uint32_t> atomTags, std::span<const AtomDynamics> atomDynamics,
                                    std::span<const Molecule> moleculeData, const SimulationBox simulationBox,
                                    const ForceField forceField,
                                    std::vector<std::size_t> numberOfIntegerMoleculesPerComponent,
                                    std::optional<Framework> framework)
{
  return LAMMPS::exportSystem(components, atomData, atomTags, atomDynamics, moleculeData, simulationBox, forceField,
                              numberOfIntegerMoleculesPerComponent, framework)
      .data;
}
