// End-of-cycle retained energies. All energies are extensive kJ/mol of simulation boxes.
// This observer consumes the same signed energy increments as the MC driver.
namespace
{
constexpr std::string_view hostGuestHeader =
    "cycle,N,T_K,P_Pa,U_total_kJ_mol,U_host_kJ_mol,hg_VDW_kJ_mol,hg_tail_kJ_mol,mbx_tot_kJ_mol,"
    "X_wall_C_kJ_mol,X_core_O_kJ_mol,link_r12_kJ_mol,link_r6_kJ_mol,link_exp_kJ_mol,"
    "X_Morse_kJ_mol,X_local_kJ_mol,link_radial_kJ_mol,link_P2_kJ_mol,"
    "E2b_kJ_mol,E3b_kJ_mol,E4b_kJ_mol,Edisp_kJ_mol,Eelec_perm_kJ_mol,Eelec_ind_kJ_mol,"
    "hg_residual_kJ_mol,mbx_residual_kJ_mol,total_residual_kJ_mol,"
    "Eperm_hg_kJ_mol,Eperm_gg_kJ_mol,Eind_host_field_kJ_mol,Eind_guest_field_kJ_mol,Eind_solver_kJ_mol,"
    "field_split_valid,X_element";

void recordFieldComponents(RunningEnergy::HGValues& v, const MBXEngine::FieldSplit& split,
                           const RunningEnergy::HGValues* retained = nullptr)
{
  using E = RunningEnergy;
  const double scale = 1.0 / Units::EnergyToKCalPerMol;
  v[E::HGPerm] = split.permanentHostGuest * scale;
  v[E::IndHostField] = split.inducedByHostField * scale;
  v[E::IndSolver] = split.solverCorrection * scale;
  v[E::MissingFields] = split.valid ? 0.0 : 1.0;
  if (retained)
    for (std::size_t i = E::HGPerm; i < E::HGCount; ++i) v[i] -= (*retained)[i];
}

std::string_view checkHostGuestLogSupport(const System& sys, bool surrogateBlocks, std::vector<bool>& sites,
                                          std::string& element)
{
  sites.clear();
  element.clear();
  if (sys.hasExternalField || sys.forceField.mbxCBMC.gpuTrialEnergies ||
      sys.forceField.mbxCBMC.gpuFrameworkPairDifference ||
      std::ranges::any_of(sys.interpolationGrids, [](const auto& grid) { return grid.has_value(); }))
    return "direct framework pair sums without grids, external fields or GPU-only trial sums";
  // The inner moves of a surrogate MBX block retain the terms of its reference model.
  // Only the total is replaced at the exact end point.
  if (surrogateBlocks) return "exact MBX terms at each accepted move, without surrogate MBX CBMC blocks";

  const auto& ff = sys.forceField;
  const auto& guest = ff.orientationRows.front();
  if (guest.center == guest.terminal || sys.components.size() != 1 || !sys.components.front().rigid ||
      sys.components.front().definedAtoms.size() != 3)
    return "one rigid triatomic AB2 guest";
  const auto& def = sys.components.front().definedAtoms;
  const std::size_t nCenter =
      (def[0].first.type == guest.center) + (def[1].first.type == guest.center) + (def[2].first.type == guest.center);
  const std::size_t nTerm = (def[0].first.type == guest.terminal) + (def[1].first.type == guest.terminal) +
                            (def[2].first.type == guest.terminal);
  if (nCenter != 1 || nTerm != 2) return "one center and two terminal sites matching the orientation rows";
  sites.assign(ff.pseudoAtoms.size(), false);
  for (const auto& row : ff.orientationRows)
  {
    if (row.center != guest.center || row.terminal != guest.terminal) return "one oriented guest type";
    if (row.angular) sites[row.host] = true;
  }
  for (const auto& row : ff.orientationRows)
    if (!row.angular && sites[row.host]) return "distinct X and linker atom types";
  std::vector<bool> checked(sites.size(), false);
  for (const auto& h : sys.spanOfFrameworkAtoms())
  {
    if (h.scalingVDW != 1.0) return "full site coupling";
    if (checked[h.type]) continue;
    checked[h.type] = true;
    if (sites[h.type])
    {
      const auto z = ff.pseudoAtoms[h.type].atomicNumber;
      if (z == 0 || z >= PredefinedElements::predefinedElements.size())
        return "an element symbol for each angular-Morse site";
      const auto& symbol = PredefinedElements::predefinedElements[z]._chemicalSymbol;
      if (!element.empty() && element != symbol) return "one element for X per system";
      element = symbol;
    }
    for (auto guestType : {guest.center, guest.terminal})
    {
      const auto& p = ff(h.type, guestType);
      using Type = VDWParameters::Type;
      if (p.shift != 0.0 ||
          (p.type != Type::LennardJones && p.type != Type::None && p.type != Type::Potential12_6 &&
           !(p.type == Type::HydratedIonWater && p.parameters.z == 0.0) &&
           !(sites[h.type] && (p.type == Type::BuckingHam || p.type == Type::Morse))))
        return "unshifted 12-6, exp + 12-6 or X wall pairs";
    }
  }
  if (element.empty() || sys.uffGPUHostGuest) return "explicit angular-Morse sites and the resolved CPU radial endpoint";
  return {};
}
}

void System::validateHostGuestLog(bool surrogateBlocks) const
{
  const auto option = mbx.acceleration.requested.find("PrintHostGuestTerms");
  if (option == mbx.acceleration.requested.end() || !option->second || !usesMBX() ||
      !std::ranges::any_of(forceField.orientationRows, [](const auto& row) { return row.angular; }))
    return;
  std::vector<bool> sites;
  std::string element;
  if (const auto why = checkHostGuestLogSupport(*this, surrogateBlocks, sites, element); !why.empty())
    throw std::invalid_argument(std::format("PrintHostGuestTerms requires {}", why));
}

// The general energy log enables the companion on supported Final FF inputs.
// Explicit requests are checked strictly. Do not label uninterpretable pairs as XDM.
void System::beginHostGuestLog(std::size_t id, bool resume, std::size_t completed, bool surrogateBlocks)
{
  auto& stream = energyTermsLogSink.hostGuestStream;
  stream.reset();
  auto& element = energyTermsLogSink.hostGuestElement;
  element.clear();
  auto& sites = forceField.logMorseSite;
  sites.clear();
  const auto option = mbx.acceleration.requested.find("PrintHostGuestTerms");
  const bool explicitRequest = option != mbx.acceleration.requested.end();
  // The linker correction by itself does not define an angular-Morse center X.
  if (!(explicitRequest ? option->second : writeEnergyLog) || !usesMBX() ||
      !std::ranges::any_of(forceField.orientationRows, [](const auto& row) { return row.angular; })) return;
  if (const auto why = checkHostGuestLogSupport(*this, surrogateBlocks, sites, element); !why.empty())
  {
    sites.clear();
    element.clear();
    if (explicitRequest) throw std::invalid_argument(std::format("PrintHostGuestTerms requires {}", why));
    std::println(std::cerr, "Skipping host-guest component CSV (requires {})", why);
    return;
  }
  forceField.logCenterType = forceField.orientationRows.front().center;

  const auto path = std::filesystem::path("output") / std::format("host_guest_terms.s{}.csv", id);
  const bool append = resume && std::filesystem::exists(path) && std::filesystem::file_size(path);
  if (append)
  {
    std::ifstream old(path);
    std::string row;
    if (!std::getline(old, row) || row != hostGuestHeader)
      throw std::runtime_error("Incompatible host-guest log at restart");
    std::size_t last = 0;
    while (std::getline(old, row))
    {
      const auto n = std::stoull(row);
      if (n <= last || n > completed || old.eof() || !row.ends_with("," + element) ||
          std::ranges::count(row, ',') != std::ranges::count(hostGuestHeader, ','))
        throw std::runtime_error("Conflicting or truncated host-guest rows at restart. Preserve the old CSV separately.");
      last = n;
    }
    if (!old.eof() || last != completed) throw std::runtime_error("Host-guest log does not end at the checkpoint");
  }
  // Binary files do not contain output-only fields. Rebuild them once on a
  // continuation without replacing the retained energy or drawing any RNG.
  if (resume) runningEnergies.hostGuest = computeMBXEnergies().hostGuest;
  stream = std::make_unique<std::ofstream>(path, append ? std::ios::app : std::ios::trunc);
  if (!append) std::println(*stream, "{}", hostGuestHeader);
  if (!stream->flush()) throw std::runtime_error("Cannot open " + path.string());
}

void System::writeHostGuestLog(std::size_t cycle) const
{
  using E = RunningEnergy;
  const auto& stream = energyTermsLogSink.hostGuestStream;
  if (!stream) return;
  const auto& e = runningEnergies;
  if (!e.hostGuest) throw std::runtime_error("Missing host-guest components at production sample");
  const auto& v = *e.hostGuest;
  const double conv = Units::EnergyToKJPerMol;
  const double hg = std::accumulate(v.begin(), v.begin() + E::MBX2, 0.0);
  const double mb = std::accumulate(v.begin() + E::MBX2, v.begin() + E::HGPerm, 0.0);
  const double dhg = (e.frameworkMoleculeVDW - hg) * conv;
  const double dmb = (e.mbxEnergy - mb) * conv;
  const double dtot = (e.potentialEnergy() - (e.frameworkInternal + e.tail + hg + mb)) * conv;
  // The ledgers are updated move by move alongside the running energies, so they part by round-off over a long run.
  // The log only reports: a finite mismatch is written to its columns (and noted once), not a reason to stop the
  // simulation; a non-finite one means the ledger is broken.
  for (double delta : {dhg, dmb, dtot})
    if (!isFiniteDouble(delta))
      throw std::runtime_error(std::format("Unbalanced host-guest components at cycle {} (HG, MBX, total)={} {} {} kJ/mol",
                                           cycle, dhg, dmb, dtot));
  const double scale = 1.0 + std::abs(e.potentialEnergy() * conv);
  if (std::max({std::abs(dhg), std::abs(dmb), std::abs(dtot)}) > 1.e-5 * std::max(1.0, 1.e-3 * scale))
  {
    static std::atomic<bool> warned{false};
    if (!warned.exchange(true))
      std::print(std::cerr,
                 "Warning: host-guest components differ from the running energies at cycle {} (HG, MBX, total)={} {} {} "
                 "kJ/mol; the differences are written to the host-guest log\n",
                 cycle, dhg, dmb, dtot);
  }
  auto& f = *stream;
  f << std::setprecision(17) << cycle << ',' << numberOfIntegerMolecules() << ',' << temperature << ','
    << input_pressure << ',' << e.potentialEnergy()*conv << ',' << e.frameworkInternal*conv << ','
    << e.frameworkMoleculeVDW*conv << ',' << e.tail*conv << ',' << e.mbxEnergy*conv;
  for (std::size_t i = 0; i < E::HGPerm; ++i) f << ',' << v[i]*conv;
  f << ',' << dhg << ',' << dmb << ',' << dtot;
  if (v[E::MissingFields] == 0.0)
  {
    f << ',' << v[E::HGPerm]*conv << ',' << (v[E::MBXPerm] - v[E::HGPerm])*conv
      << ',' << v[E::IndHostField]*conv << ',' << (v[E::MBXInd] - v[E::IndHostField] - v[E::IndSolver])*conv
      << ',' << v[E::IndSolver]*conv << ",1";
  }
  else
    f << ",,,,,,0";  // No independent source field, e.g. explicit host charges. Preserve both totals.
  f << ',' << energyTermsLogSink.hostGuestElement << '\n';
  if (!mbx.acceleration.bufferedEnergyLog) f.flush();
  if (!f) throw std::runtime_error("Failed to write host-guest components");
}
