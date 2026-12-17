module;

export module mbx_energy_log;

import std;

import running_energy;

/// The column names of the energy log of the accepted moves with MBX; flexible water has the one-body energy too.
export std::string_view mbxAcceptedEnergyHeader(bool flexibleWater);

/// The column names of the energy log of the Widom insertions with MBX.
export std::string_view mbxWidomEnergyHeader();

/// Throws when 'terms' does not have the seven energy terms of MBX; 'log' names the log in the message.
export void requireMBXEnergyTerms(std::span<const double> terms, std::string_view log);

/// Writes the energy columns of a log row: the terms of the force field that MBX leaves in place, the energy of MBX,
/// and its terms ('terms' in internal units, the one-body energy first and only written with 'oneBody').
export void writeMBXEnergyColumns(std::ostream& output, const RunningEnergy& energy, std::span<const double> terms,
                                  bool oneBody);

/// Opens the validation log of the induced dipoles next to the energy log at 'energyLogPath', sets 'validationPath'
/// to its name, and writes the column names in a new or empty file.
export std::unique_ptr<std::ofstream> openMBXValidationLog(const std::string& energyLogPath, bool append,
                                                           std::string& validationPath);
