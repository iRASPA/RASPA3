module;

module mbx_engine;

import std;

// The engine of a build without MBX: it holds nothing and refuses every evaluation.
struct MBXEngine::AcceptedPairCache
{
};

struct MBXEngine::CO2Clusters
{
};

struct MBXEngine::Slot
{
};

struct MBXEngine::GuestReference
{
};

std::string MBXEngine::prepareGuestEwald(const std::string&, const Host&, const Configuration&, bool)
{
  return "MBX is not configured";
}

double MBXEngine::guestEwaldTrial(const Configuration&, const Configuration&, std::optional<std::size_t>,
                                  std::span<const double>)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

std::array<double, 2> MBXEngine::guestEwaldEndpoint(const Configuration&)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

MBXEngine::DirectPolarizationProbe MBXEngine::buildDirectPolarizationProbe(
    const std::string&, const Host&, const std::array<double, 9>&, const std::array<double, 9>&, const std::string&,
    const std::vector<std::string>&, std::span<const double>, std::size_t, bool)
{
  return {};
}

struct MBXEngine::DeviceField
{
};

bool MBXEngine::available() noexcept { return false; }

bool MBXEngine::supportsClusterDefault(const std::string&, const Host&, bool, bool, bool, bool) { return false; }
bool MBXEngine::supportsReciprocalDispersion() noexcept { return false; }
bool MBXEngine::supportsGPUDispersionBase() noexcept { return false; }
bool MBXEngine::supportsWaterDispersionBase(const std::string&, const Host&) noexcept { return false; }
bool MBXEngine::supportsConditionalWaterGraph() noexcept { return false; }

bool MBXEngine::gradientsWithoutMutualInduction() noexcept { return false; }

void MBXEngine::requireGPUPME()
{
  throw std::runtime_error("MBXUseGPUPME requires RASPA built with -DBUILD_MBX_GPU_PME=ON");
}

void MBXEngine::requestCUDADevice() noexcept {}

MBXEngine::Terms MBXEngine::energy(const std::string&, const Host&, double, const Configuration&, const Options&,
                                   double*)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

MBXEngine::Terms MBXEngine::energyAndGradients(const std::string&, const Host&, double, const Configuration&,
                                               std::span<double>, std::array<double, 9>&, bool, bool, bool)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

double MBXEngine::fullEnergyAndGradients(const std::string&, const Host&, const Configuration&, std::span<double>, bool,
                                         std::atomic_size_t*, std::array<double, 9>*, bool, unsigned,
                                         std::array<double, 8>*)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

double MBXEngine::bareHostEnergy(const std::string&, const Host&)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

MBXEngine::PressureStencil MBXEngine::pressureStencil(const std::string&, const Host&, const std::array<Host, 2>&, bool)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

double MBXEngine::waterESPMaximumCellLength(const std::string&)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

bool MBXEngine::symmetricDipoleVirial() { return false; }

std::array<std::array<int, 3>, 2> MBXEngine::minimizationMeshes(const std::string&, const Host&)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

double MBXEngine::waterDeformation(const std::array<double, 9>&)
{
  throw std::runtime_error("MBXWaterOneBodyDA requires a build with MBX");
}

double MBXEngine::largestCutOff(const std::string&)
{
  throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
}

void MBXEngine::clear() {}
void MBXEngine::forgetEnergies() {}

MBXEngine::Statistics& MBXEngine::Statistics::operator+=(const Statistics&) noexcept { return *this; }
MBXEngine::Statistics MBXEngine::Statistics::since(const Statistics&) const noexcept { return {}; }

MBXEngine::MBXEngine() = default;
MBXEngine::~MBXEngine() = default;
MBXEngine::MBXEngine(MBXEngine&& other) noexcept = default;
MBXEngine& MBXEngine::operator=(MBXEngine&& other) noexcept = default;
MBXEngine::MBXEngine(const MBXEngine&) : slots() {}
MBXEngine& MBXEngine::operator=(const MBXEngine&) { return *this; }
