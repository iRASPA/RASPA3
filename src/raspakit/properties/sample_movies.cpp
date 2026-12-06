module;

module sample_movies;

import std;

import archive;
import double3;
import stringutils;
import atom;
import component;
import simulationbox;
import forcefield;
import units;
import skelement;

SampleMovie::SampleMovie(std::size_t systemId, std::size_t sampleEvery, bool restrictToBox, std::optional<std::string> tag) : 
                         sampleEvery(sampleEvery), restrictToBox(restrictToBox), tag(tag)
{
  // an interval of zero is a division by zero at the first frame
  if (sampleEvery == 0uz) throw std::runtime_error("SampleMovie: the sampling interval must be at least 1\n");
  // the file is started afresh with the first frame (see 'update'), not here: a run resumed from a binary restart
  // constructs the writer before the restart is read, and truncating here wiped the frames recorded so far
  std::filesystem::create_directory("movies");
}

void SampleMovie::update(const ForceField &forceField, std::size_t systemId, const SimulationBox simulationBox,
                         std::span<Atom> moleculeAtomPositions, const std::vector<Component> &components,
                         const std::vector<std::size_t> &numberOfMoleculesPerComponent,
                         std::size_t currentCycle, std::span<const Atom> frameworkAtoms)
{
  if (currentCycle % sampleEvery == 0)
  {
    std::filesystem::create_directory("movies");

    // the first frame of a run starts the file; a resumed run (modelNumber restored) appends to it
    std::ofstream stream(std::format("movies/movie{}.s{}.pdb", tag.value_or(""), systemId),
                         modelNumber == 1 ? std::ios_base::trunc : std::ios_base::app);

    std::print(stream, "MODEL {:>4}\n", modelNumber);
    std::print(stream, "CRYST1{:9.3f}{:9.3f}{:9.3f}{:7.2f}{:7.2f}{:7.2f}\n", simulationBox.lengthA,
               simulationBox.lengthB, simulationBox.lengthC, simulationBox.angleAlpha * 180.0 / std::numbers::pi,
               simulationBox.angleBeta * 180.0 / std::numbers::pi, simulationBox.angleGamma * 180.0 / std::numbers::pi);

    // an atomic number past the table of elements (a pseudo-atom given a wrong one) is written without a symbol
    const auto chemicalSymbol = [](std::size_t atomicNumber) -> std::string
    {
      return atomicNumber < PredefinedElements::predefinedElements.size()
                 ? PredefinedElements::predefinedElements[atomicNumber]._chemicalSymbol
                 : std::string{};
    };
    // the serial number has five columns: it wraps around past 99999, as is the custom for large PDB files
    const auto pdbSerial = [](std::size_t serial) { return serial % 100000uz; };

    std::size_t serialNumber{1};
    for (const Atom &atom : frameworkAtoms)
    {
      double3 position = atom.position;
      if (restrictToBox)
      {
        position = simulationBox.mapToBox(position);
      }
      std::size_t atomicNumber = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].atomicNumber;
      std::string name = std::format("{:<4}", forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].name);
      std::string chemicalElement = chemicalSymbol(atomicNumber);
      bool print_to_output = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].printToPDB;
      if (print_to_output)
      {
        std::print(stream,
                   "ATOM  {:>5} {:4}{:1}{:>3} {:1}{:>4}{:1}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}      {:<4}{:>2}\n",
                   pdbSerial(serialNumber), name.substr(0, 4), ' ', " ", ' ', 0, ' ', position.x, position.y,
                   position.z, 1.0,
                   0.0, ' ', chemicalElement);
        ++serialNumber;
      }
    }

    std::size_t index{0};
    for (std::size_t l = 0; l != components.size(); ++l)
    {
      std::size_t size = components[l].atoms.size();

      for (std::size_t m = 0; m != numberOfMoleculesPerComponent[l]; ++m)
      {
        // '&moleculeAtomPositions[index]' was formed past the end for a molecule of no atoms or a short span
        if (index + size > moleculeAtomPositions.size())
        {
          throw std::runtime_error("SampleMovie: fewer atoms than the molecules of the components hold\n");
        }
        std::span<Atom> span = moleculeAtomPositions.subspan(index, size);

        double3 shift_to_unit_box{};
        if(restrictToBox)
        {
          double3 com = components[l].computeCenterOfMass(span);
          double3 com_pbc = simulationBox.mapToBox(com);
          shift_to_unit_box = com - com_pbc;
        }

        // loop over molecules
        for (std::size_t i = 0; i != span.size(); i++)
        {
          Atom atom = span[i];
          double3 position = atom.position - shift_to_unit_box;
          std::size_t atomicNumber = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].atomicNumber;
          std::string name = std::format("{:<4}", forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].name);
          std::string chemicalElement = chemicalSymbol(atomicNumber);
          bool print_to_output = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].printToPDB;
          if(print_to_output)
          {
            // The occupancy of an atom of a fractional molecule is its coupling to the system. Such a molecule was
            // written as any other, and one that is switched off sits where it pleases, inside the framework or on
            // top of another molecule, with nothing in the frame to tell it apart.
            const double occupancy = atom.isFractional ? std::clamp(atom.scalingVDW, 0.0, 1.0) : 1.0;
            std::print(stream,
                       "ATOM  {:>5} {:4}{:1}{:>3} {:1}{:>4}{:1}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}      {:<4}{:>2}\n",
                       pdbSerial(serialNumber), name.substr(0, 4), ' ', " ", ' ', 0, ' ', position.x, position.y,
                       position.z,
                       occupancy, 0.0, ' ', chemicalElement);
            ++serialNumber;
          }
        }
        index += size;
      }
    }


    //for (int index = 1; const Atom &atom : atomData)
    //{
    //  std::size_t atomicNumber = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].atomicNumber;
    //  std::string name = std::format("{:<4}", forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].name);
    //  std::string chemicalElement = PredefinedElements::predefinedElements[atomicNumber]._chemicalSymbol;
    //  bool print_to_output = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].printToPDB;
    //  if(print_to_output)
    //  {
    //    std::print(stream,
    //               "ATOM  {:>5} {:4}{:1}{:>3} {:1}{:>4}{:1}   {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}      {:<4}{:>2}\n",
    //               index, name.substr(0, 4), ' ', " ", ' ', 0, ' ', atom.position.x, atom.position.y, atom.position.z,
    //               1.0, 0.0, ' ', chemicalElement);
    //    ++index;
    //  }
    //}
    stream << "ENDMDL\n";
    ++modelNumber;
  }
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const SampleMovie &m)
{
  archive << m.versionNumber;

  archive << m.sampleEvery;
  // the file name and the frame numbering continue where the interrupted run left off
  archive << m.restrictToBox;
  archive << m.tag;
  archive << m.modelNumber;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, SampleMovie &m)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > m.versionNumber && !(archive.preOfficialMerge && versionNumber == 2))
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'SampleMovie' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> m.sampleEvery;
  archive >> m.restrictToBox;
  archive >> m.tag;
  archive >> m.modelNumber;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("SampleMovie: Error in binary restart\n"));
  }
#endif

  return archive;
}
