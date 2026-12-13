#pragma once

// Packed host/kernel layouts for the double-precision CBMC pair evaluator.
// Atom types index the ordinary RASPA force-field pair table. Coordinates are in Angstrom.
namespace raspa_cbmc_device
{
struct Site
{
  double x, y, z, charge;
  unsigned int type, molecule;
};

struct Potential
{
  double a, b, c, shift;
  int kind; // 0 = none, 1 = Lennard-Jones (4 epsilon and sigma^6), 2 = Morse
  int reserved;
};

struct Settings
{
  double cell[9], inverse[9]; // row major
  double frameworkVdw2, guestVdw2, coulomb2, overlap;
  double alpha, coulombFactor, rrMin, rrMax, inverseSpacing;
  int types, rectangular;
  unsigned int skipped;
  int hasSkipped;
};

struct Result
{
  double frameworkVdw, frameworkCharge, guestVdw, guestCharge;
  unsigned int hostClash, guestClash;
};
}

extern "C" int raspa_device_cbmc_pairs(
    const raspa_cbmc_device::Settings* settings, const raspa_cbmc_device::Site* framework, int nFramework,
    const raspa_cbmc_device::Site* guests, int nGuests, const raspa_cbmc_device::Site* trials, int candidates,
    int sitesPerTrial, const raspa_cbmc_device::Potential* potentials, const double* coefficients,
    int nCoefficients, raspa_cbmc_device::Result* result,
    bool residentGuests = false, const void* acceptedOwner = nullptr) noexcept;

extern "C" int raspa_device_cbmc_pairs_profiled(
    const raspa_cbmc_device::Settings* settings, const raspa_cbmc_device::Site* framework, int nFramework,
    const raspa_cbmc_device::Site* guests, int nGuests, const raspa_cbmc_device::Site* trials, int candidates,
    int sitesPerTrial, const raspa_cbmc_device::Potential* potentials, const double* coefficients,
    int nCoefficients, raspa_cbmc_device::Result* result,
    bool residentGuests, const void* acceptedOwner, double* phaseSeconds) noexcept;

extern "C" int raspa_device_cbmc_pairs_buffered(
    const raspa_cbmc_device::Settings* settings, const raspa_cbmc_device::Site* framework, int nFramework,
    const raspa_cbmc_device::Site* guests, int nGuests, const raspa_cbmc_device::Site* trials, int candidates,
    int sitesPerTrial, const raspa_cbmc_device::Potential* potentials, const double* coefficients,
    int nCoefficients, raspa_cbmc_device::Result* result,
    bool residentGuests, const void* acceptedOwner, double* phaseSeconds, bool buffered) noexcept;

extern "C" int raspa_device_cbmc_pairs_versioned(
    const raspa_cbmc_device::Settings* settings, const raspa_cbmc_device::Site* framework, int nFramework,
    const raspa_cbmc_device::Site* guests, int nGuests, const raspa_cbmc_device::Site* trials, int candidates,
    int sitesPerTrial, const raspa_cbmc_device::Potential* potentials, const double* coefficients,
    int nCoefficients, raspa_cbmc_device::Result* result,
    bool residentGuests, const void* acceptedOwner, double* phaseSeconds, bool buffered,
    unsigned long long frameworkVersion, unsigned long long potentialsVersion,
    unsigned long long tableVersion) noexcept;
