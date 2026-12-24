// One isolated binary TMMC system per worker. Save a bounded number of real configurations.
// The coordinator consumes the manifest only after a successful exit and histogram validation.
bool jointCaptureEnabled()
{
  static const bool enabled = std::getenv("RASPA_JOINT_TMMC_CAPTURE") && std::getenv("RASPA_JOINT_TMMC_WORKER");
  return enabled;
}

void verifyJointStart(const System& system)
{
  if (!jointCaptureEnabled() || !std::filesystem::exists("joint-start/coordinates.json")) return;
  const auto expected = nlohmann::json::parse(std::ifstream("joint-start/coordinates.json"));
  const auto loaded = system.moleculeCoordinatesJSON();
  for (const auto& component : system.components)
    if (expected.at(component.name) != loaded.at(component.name))
      throw std::runtime_error("Joint helper coordinates changed during restart construction");
  std::ofstream out("joint-start/loaded.json");
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out << loaded.dump() << '\n';
  out.close();
}

void captureJointFaces(const System& system)
{
  const auto& m = *system.tmmc.joint;
  if (!jointCaptureEnabled() || !m.trackCrossings || m.equilibration || !m.pathSteps) return;
  // One first hit per face in each half, keeping the later hit. The terminal configuration
  // is always available for a same-window continuation with a new random stream.
  static thread_local std::array<std::size_t, 4> saved{};
  static thread_local nlohmann::json manifest;
  if (m.pathSteps == 1)
  {
    saved = {};
    manifest = nlohmann::json::object();
  }
  const std::size_t phase = m.pathSteps <= m.plannedSteps / 2 ? 1uz : 2uz;
  const auto& n = system.numberOfIntegerMoleculesPerComponent;
  const auto store = [&](std::size_t slot)
  {
    const auto name = std::format("face-{}.json", slot);
    std::ofstream out(std::filesystem::path("tmmc") / name);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << system.moleculeCoordinatesJSON().dump() << '\n';
    out.close();
    manifest[name] = {{"step", m.pathSteps}, {"counts", {n[0], n[1]}}};
  };
  for (std::size_t k = 0; k < 4; ++k)
  {
    if (saved[k] == phase || n[k / 2] != (k % 2 ? m.maxMacrostate[k / 2] : m.minMacrostate[k / 2])) continue;
    store(k);
    saved[k] = phase;
  }
  if (m.pathSteps == m.plannedSteps)
  {
    store(4);
    std::ofstream out("tmmc/handoff.json");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << manifest.dump() << '\n';
    out.close();
  }
}
