module;

module mbx_energy_log;

import std;

import running_energy;
import units;

std::string_view mbxAcceptedEnergyHeader(bool flexibleWater)
{
  return flexibleWater ? "type,component,N,total,hg_VDW,hg_tail,mbx_tot,E1b,E2b,E3b,E4b,Edisp,Eelec_perm,Eelec_ind,"
                         "E_diff,Pacc\n"
                       : "type,component,N,total,hg_VDW,hg_tail,mbx_tot,E2b,E3b,E4b,Edisp,Eelec_perm,Eelec_ind,"
                         "E_diff,Pacc\n";
}

std::string_view mbxWidomEnergyHeader()
{
  return "component,N,trial_N,current_total,trial_total,hg_VDW,hg_tail,mbx_tot,E2b,E3b,E4b,Edisp,"
         "Eelec_perm,Eelec_ind,E_insert,weight,weighted_E_insert\n";
}

void requireMBXEnergyTerms(std::span<const double> terms, std::string_view log)
{
  if (terms.size() != 7)
    throw std::invalid_argument(std::format("{} MBX energy log requires 7 subterms, received {}", log, terms.size()));
}

void writeMBXEnergyColumns(std::ostream& output, const RunningEnergy& energy, std::span<const double> terms,
                           bool oneBody)
{
  output << energy.frameworkMoleculeVDW << ',' << energy.tail << ',' << energy.mbxEnergy << ',';
  for (const double term : terms.subspan(oneBody ? 0 : 1)) output << term / Units::EnergyToKCalPerMol << ',';
}

std::unique_ptr<std::ofstream> openMBXValidationLog(const std::string& energyLogPath, bool append,
                                                    std::string& validationPath)
{
  const std::filesystem::path file(energyLogPath);
  if (!file.parent_path().empty()) std::filesystem::create_directories(file.parent_path());
  validationPath = (file.parent_path() / ("mbx_validation." + file.filename().string())).string();
  const bool header =
      !append || !std::filesystem::exists(validationPath) || !std::filesystem::file_size(validationPath);
  auto stream = std::make_unique<std::ofstream>(validationPath, append ? std::ios::app : std::ios::out);
  if (!*stream) throw std::runtime_error("Cannot open " + validationPath);
  if (header)
    std::println(*stream,
                 "phase,cycle,step,component,esp_evaluation,checked,trial_dU_kcal_mol,reference_dU_kcal_mol,"
                 "dU_error_kcal_mol,state_error_kcal_mol,permanent_error_kcal_mol,induced_error_kcal_mol,"
                 "threshold_kcal_mol,above_threshold,pcg_residual_squared,hylleraas_correction_kcal_mol,"
                 "move,stage2_draw,stage2_probability,stage2_accept,reference_stage2_probability,reference_stage2_"
                 "accept,changed");
  return stream;
}
