module;

module pseudo_atom;

import std;

import archive;

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const PseudoAtom &a)
{
  archive << a.versionNumber;

  archive << a.name;
  archive << a.framework;
  archive << a.mass;
  archive << a.charge;
  archive << a.polarizability;
  archive << a.atomicNumber;
  archive << a.oxidationState;
  archive << a.printToPDB;
  archive << a.source;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, PseudoAtom &a)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > a.versionNumber && !(archive.preOfficialMerge && versionNumber == 2))
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'PseudoAtom' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> a.name;
  archive >> a.framework;
  archive >> a.mass;
  archive >> a.charge;
  archive >> a.polarizability;
  archive >> a.atomicNumber;
  archive >> a.oxidationState;
  archive >> a.printToPDB;
  archive >> a.source;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("PseudoAtom: Error in binary restart\n"));
  }
#endif

  return archive;
}

bool PseudoAtom::operator==(const PseudoAtom &other) const
{
  return (versionNumber == other.versionNumber && framework == other.framework && name == other.name &&
          mass == other.mass && charge == other.charge && polarizability == other.polarizability &&
          atomicNumber == other.atomicNumber && oxidationState == other.oxidationState &&
          printToPDB == other.printToPDB && source == other.source);
}
