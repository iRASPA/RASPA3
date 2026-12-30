module;

module triquintic_derivative_factor;

import std;

import archive;

// In the namespace of the class, where its friend declarations put the two operators: they were defined in the
// global namespace, as two other functions, and the ones the class declares had no definition to link to.
namespace Potentials
{
Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const TriquinticDerivativeFactor &e)
{
  archive << e.energy;
  archive << e.firstDerivativeFactor;
  archive << e.secondDerivativeFactor;
  archive << e.thirdDerivativeFactor;
  archive << e.fourthDerivativeFactor;
  archive << e.fifthDerivativeFactor;
  archive << e.sixthDerivativeFactor;

#if DEBUG_ARCHIVE
  archive << static_cast<uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, TriquinticDerivativeFactor &e)
{
  archive >> e.energy;
  archive >> e.firstDerivativeFactor;
  archive >> e.secondDerivativeFactor;
  archive >> e.thirdDerivativeFactor;
  archive >> e.fourthDerivativeFactor;
  archive >> e.fifthDerivativeFactor;
  archive >> e.sixthDerivativeFactor;

#if DEBUG_ARCHIVE
  uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("Potentials::TriquinticDerivativeFactor: Error in binary restart\n"));
  }
#endif

  return archive;
}
}  // namespace Potentials
