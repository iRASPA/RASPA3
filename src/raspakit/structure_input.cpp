module;

module structure_input;

import std;

import double3;
import simulationbox;
import framework;
import forcefield;
import vdwparameters;
import atom;

import unit_cell;
import crystal;
import pair_interactions;

namespace StructureInput
{

UnitCell makeUnitCell(const SimulationBox& simulationBox)
{
  UnitCell::Type type =
      simulationBox.type == SimulationBox::Type::Rectangular ? UnitCell::Type::Rectangular : UnitCell::Type::Triclinic;

  return UnitCell(simulationBox.cell, type);
}

Crystal makeCrystal(const Framework& framework)
{
  Crystal crystal{};

  crystal.name = framework.name;
  crystal.spaceGroupHallNumber = framework.spaceGroupHallNumber;
  crystal.unitCell = makeUnitCell(framework.simulationBox);
  crystal.mass = framework.unitCellMass;

  crystal.atoms.reserve(framework.unitCellAtoms.size());
  for (const Atom& atom : framework.unitCellAtoms)
  {
    crystal.atoms.push_back(
        CrystalAtom{.position = atom.position, .charge = atom.charge, .type = static_cast<std::size_t>(atom.type)});
  }

  crystal.fractionalPositions = framework.fractionalAtomPositionsUnitCell();

  return crystal;
}

PairInteractions makeInteractions(const ForceField& forceField)
{
  PairInteractions interactions{};

  std::size_t numberOfTypes = forceField.numberOfPseudoAtoms;
  interactions.numberOfTypes = numberOfTypes;

  interactions.names.reserve(numberOfTypes);
  interactions.charges.reserve(numberOfTypes);
  for (std::size_t type = 0; type < numberOfTypes; ++type)
  {
    interactions.names.push_back(forceField.pseudoAtoms[type].name);
    interactions.charges.push_back(forceField.pseudoAtoms[type].charge);
  }

  interactions.parameters.resize(numberOfTypes * numberOfTypes);
  std::vector<std::string> otherForms(numberOfTypes * numberOfTypes);
  bool anyOtherForm = false;
  for (std::size_t row = 0; row < numberOfTypes; ++row)
  {
    for (std::size_t column = 0; column < numberOfTypes; ++column)
    {
      const VDWParameters& parameters = forceField(row, column);
      interactions.parameters[row * numberOfTypes + column] =
          PairParameters{.sizeParameter = parameters.sizeParameter(),
                         .strengthParameter = parameters.strengthParameter(),
                         .shift = parameters.shift};
      // What the three numbers are numbers of goes along: they are the whole pair for the plain Lennard-Jones
      // form (truncated, or shifted by 'shift') and for A / r^12 - B / r^6 with an attraction, which is that
      // pair. Of every other form they are a size and a well depth at most (a 9-6, exp-6, repulsive or
      // Feynman-Hibbs pair, or a Lennard-Jones pair that is switched or force-shifted towards the cut-off, of
      // which 'shift' is nought), or nothing at all (a Buckingham or a Morse pair): the table says which pairs
      // those are, so that a route that works out an energy can refuse them and a route that reads radii can
      // refuse the ones without a size. They went in as three numbers like the others, and were evaluated as
      // the 12-6 pair they are not, or as no interaction.
      const bool asEvaluated =
          parameters.type == VDWParameters::Type::None || parameters.type == VDWParameters::Type::LennardJones ||
          (parameters.type == VDWParameters::Type::Potential12_6 && parameters.sizeParameter() > 0.0);
      if (!asEvaluated)
      {
        otherForms[row * numberOfTypes + column] = VDWParameters::nameOfType(parameters.type);
        anyOtherForm = true;
      }
    }
  }
  if (anyOtherForm) interactions.otherForms = std::move(otherForms);

  interactions.cutOffVDW = forceField.cutOffFrameworkVDW;
  interactions.cutOffCoulomb = forceField.cutOffCoulomb;

  return interactions;
}

}  // namespace StructureInput
