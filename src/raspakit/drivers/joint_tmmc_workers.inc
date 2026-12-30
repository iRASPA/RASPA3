// Internal to the parallel_tmmc module. Process workers isolate MBX and CUDA state.
#ifdef __linux__
#include "joint_tmmc_io.inc"
namespace
{
std::string_view trimDeviceToken(std::string_view token)
{
  while (!token.empty() && (token.front() == ' ' || token.front() == '\t')) token.remove_prefix(1);
  while (!token.empty() && (token.back() == ' ' || token.back() == '\t')) token.remove_suffix(1);
  return token;
}

std::vector<std::string> visibleCudaDevices()
{
  std::vector<std::string> devices;
  if (const char* visible = std::getenv("CUDA_VISIBLE_DEVICES"); visible && *visible)
  {
    std::istringstream values(visible);
    for (std::string d; std::getline(values, d, ',');)
    {
      const auto trimmed = trimDeviceToken(d);
      if (!trimmed.empty()) devices.emplace_back(trimmed);
    }
  }
  return devices;
}

// Each worker enters a fresh directory so independent simulations cannot overwrite one another.
void writeJointInput(const std::filesystem::path& dir, const nlohmann::basic_json<nlohmann::raspa_map>& input)
{
  namespace fs = std::filesystem;
  for (const auto& file : fs::directory_iterator("."))
  {
    const auto name = file.path().filename();
    if (name == "simulation.json" || name == "walker.log" || !file.is_regular_file()) continue;
    const auto ext = name.extension();
    if (ext == ".json" || ext == ".cif" || ext == ".dat" || ext == ".def" || ext == ".nrg" || ext == ".pes" ||
        ext == ".grid" || ext == ".cube" || ext == ".block")
      fs::copy_file(file.path(), dir / name);
  }
  auto copyLocalPath = [&](std::string_view raw)
  {
    if (raw.empty() || raw == ".") return;
    const fs::path rel(raw);
    if (rel.is_absolute()) return;
    std::error_code ec;
    const fs::path base = fs::canonical(".", ec);
    const fs::path resolved = fs::weakly_canonical(rel, ec);
    if (ec || !fs::exists(resolved, ec)) return;
    const fs::path sub = resolved.lexically_relative(base);
    if (sub.empty() || sub == "." || sub.native().starts_with("..")) return;
    const auto first = sub.begin()->filename();
    if (first == "joint-tmmc" || first == "tmmc" || first == "output" || first == "movies") return;
    const fs::path target = dir / sub;
    if (target.has_parent_path()) fs::create_directories(target.parent_path());
    fs::copy(resolved, target, fs::copy_options::recursive | fs::copy_options::overwrite_existing);
  };
  if (input.contains("ForceField") && input.at("ForceField").is_string())
    copyLocalPath(input.at("ForceField").get<std::string>());
  auto copyFieldPaths = [&](const auto& obj, std::initializer_list<const char*> keys)
  {
    for (const char* key : keys)
    {
      if (!obj.contains(key)) continue;
      const auto& val = obj.at(key);
      if (val.is_string())
        copyLocalPath(val.template get<std::string>());
      else if (val.is_array())
        for (const auto& entry : val)
          if (entry.is_string()) copyLocalPath(entry.template get<std::string>());
    }
  };
  if (input.contains("Systems") && input.at("Systems").is_array())
  {
    for (const auto& sys : input.at("Systems"))
    {
      if (!sys.is_object()) continue;
      copyFieldPaths(sys, {"ForceField", "FileName", "MBXSettingsFile", "FrameworkDefinition",
                           "ExternalFieldGridFileName", "BlockingPocketsFileName"});
    }
  }
  if (input.contains("Components") && input.at("Components").is_array())
  {
    for (const auto& comp : input.at("Components"))
    {
      if (!comp.is_object()) continue;
      copyFieldPaths(comp, {"FileName", "BlockingPocketsFileName"});
    }
  }
  std::ofstream config(dir / "simulation.json");
  config.exceptions(std::ios::failbit | std::ios::badbit);
  config << input.dump(2) << '\n';
  config.close();
}

struct JointWorker
{
  int socket{-1};
  pid_t pid{-1};
  bool ownProcessGroup{false};

  JointWorker() = default;
  JointWorker(const JointWorker&) = delete;
  JointWorker& operator=(const JointWorker&) = delete;
  ~JointWorker()
  {
    if (socket != -1) ::close(socket);
    if (pid > 0)
    {
      ::kill(ownProcessGroup ? -pid : pid, SIGKILL);
      while (::waitpid(pid, nullptr, 0) < 0 && errno == EINTR)
      {
      }
    }
  }
  // A window coordinator is the leader of a process group that its walkers are in. One that ends other than by
  // a clean exit (killed for memory, a fault, an abort) leaves them running: it was reaped and its id forgotten,
  // so that the destructor, which kills the group of a worker that it still has the id of, did nothing, and the
  // walkers kept their processor and their device while the next window was given the same device. The group is
  // killed here, by the id it keeps for as long as a member of it lives.
  void endGroupOf(pid_t reaped, bool cleanExit) const
  {
    if (ownProcessGroup && reaped > 0 && !cleanExit) ::kill(-reaped, SIGKILL);
  }
  void start(const std::filesystem::path& dir, const std::string& device, bool useChannel = true,
             bool createProcessGroup = false, bool capture = false)
  {
    int fds[2]{-1, -1};
    if (useChannel && ::socketpair(AF_UNIX, SOCK_STREAM | SOCK_CLOEXEC, 0, fds))
      throw std::runtime_error("Cannot create joint TMMC socket");
    socket = fds[0];
    struct Peer
    {
      int fd;
      ~Peer()
      {
        if (fd >= 0) ::close(fd);
      }
    } peer{fds[1]};
    posix_spawn_file_actions_t actions;
    if (::posix_spawn_file_actions_init(&actions)) throw std::runtime_error("Cannot initialize walker actions");
    struct Actions
    {
      posix_spawn_file_actions_t* a;
      ~Actions() { ::posix_spawn_file_actions_destroy(a); }
    } guard{&actions};
    posix_spawnattr_t attr;
    if (::posix_spawnattr_init(&attr)) throw std::runtime_error("Cannot initialize walker spawn attributes");
    struct SpawnAttr
    {
      posix_spawnattr_t* a;
      ~SpawnAttr() { ::posix_spawnattr_destroy(a); }
    } attrGuard{&attr};
    if (createProcessGroup &&
        (::posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETPGROUP) || ::posix_spawnattr_setpgroup(&attr, 0)))
      throw std::runtime_error("Cannot configure joint TMMC process group");
    const int channel = peer.fd == 3 ? 4 : 3;
    if ((useChannel && ::posix_spawn_file_actions_adddup2(&actions, peer.fd, channel)) ||
        ::posix_spawn_file_actions_addopen(&actions, 1, "walker.log", O_WRONLY | O_CREAT | O_EXCL, 0644) ||
        ::posix_spawn_file_actions_adddup2(&actions, 1, 2))
      throw std::runtime_error("Cannot configure joint TMMC walker");
    const auto launchDirectory = std::filesystem::current_path();
    std::string raspaDirEnv;
    if (const char* raspaDir = std::getenv("RASPA_DIR"); raspaDir && *raspaDir)
    {
      const std::filesystem::path p(raspaDir);
      if (!p.is_absolute())
      {
        std::error_code ec;
        const auto absPath = std::filesystem::weakly_canonical(launchDirectory / p, ec);
        if (!ec) raspaDirEnv = "RASPA_DIR=" + absPath.string();
      }
    }
    std::string workerMarker = "RASPA_JOINT_TMMC_WORKER=1";
    std::string captureMarker = "RASPA_JOINT_TMMC_CAPTURE=1";
    std::string signal = std::format("RASPA_JOINT_TMMC_SOCKET={}", channel);
    std::string cuda = "CUDA_VISIBLE_DEVICES=" + device;
    std::vector<char*> env;
    for (auto p = ::environ; *p; ++p)
    {
      std::string_view variable(*p);
      if (variable.starts_with("RASPA_JOINT_TMMC_WORKER=") || variable.starts_with("RASPA_JOINT_TMMC_SOCKET=") ||
          variable.starts_with("RASPA_JOINT_TMMC_CAPTURE=") ||
          (!device.empty() && variable.starts_with("CUDA_VISIBLE_DEVICES=")) ||
          (!raspaDirEnv.empty() && variable.starts_with("RASPA_DIR=")))
        continue;
      env.push_back(*p);
    }
    env.push_back(workerMarker.data());
    if (capture) env.push_back(captureMarker.data());
    if (useChannel) env.push_back(signal.data());
    if (!device.empty()) env.push_back(cuda.data());
    if (!raspaDirEnv.empty()) env.push_back(raspaDirEnv.data());
    env.push_back(nullptr);
    char name[] = "raspa3";
    char* arguments[] = {name, nullptr};
    // The dispatcher has not started a thread pool. Always restore the launch directory before checking status.
    struct DirectoryRestore
    {
      std::filesystem::path previous;
      ~DirectoryRestore()
      {
        std::error_code ec;
        std::filesystem::current_path(previous, ec);
      }
    } restoreDir{launchDirectory};
    std::filesystem::current_path(dir);
    const int status = ::posix_spawn(&pid, "/proc/self/exe", &actions, &attr, arguments, env.data());
    if (status)
    {
      pid = -1;
      throw std::runtime_error(std::format("Joint ParallelTMMC could not start walker (error {})", status));
    }
    ownProcessGroup = createProcessGroup;
  }
  void join()
  {
    int status{};
    pid_t result;
    do
    {
      result = ::waitpid(pid, &status, 0);
    } while (result < 0 && errno == EINTR);
    const pid_t reaped = pid;
    pid = -1;
    const bool failed = result < 0 || !WIFEXITED(status) || WEXITSTATUS(status);
    endGroupOf(reaped, !failed);
    if (failed) throw std::runtime_error("Joint ParallelTMMC worker failed. See walker.log");
  }
  bool finished(int& code)
  {
    int status{};
    const auto rc = ::waitpid(pid, &status, WNOHANG);
    if (rc == 0 || (rc < 0 && errno == EINTR)) return false;
    if (rc < 0) throw std::runtime_error("Cannot inspect the joint window process");
    const pid_t reaped = pid;
    pid = -1;
    code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    endGroupOf(reaped, code == 0);
    return true;
  }
  void expect(std::size_t cycle)
  {
    std::size_t tag{};
    jointIO(socket, &tag, sizeof(tag), false);
    if (tag != cycle) throw std::runtime_error("Joint TMMC walkers reached different synchronization cycles");
  }
};

template <typename T>
void addFromWorker(int socket, std::vector<T>& target)
{
  std::vector<T> values(target.size());
  jointVector(socket, values, false);
  for (std::size_t i = 0; i < target.size(); ++i) target[i] += values[i];
}
}  // namespace

#include "joint_tmmc_grid.inc"
#endif

void ParallelTMMC::runJoint([[maybe_unused]] InputReader& reader)
{
#ifndef __linux__
  throw std::runtime_error("Joint ParallelTMMC currently requires Linux");
#else
  namespace fs = std::filesystem;
  if (!fs::equivalent(reader.inputDirectory, fs::current_path()))
    throw std::invalid_argument("Run Joint ParallelTMMC from the directory containing simulation.json");
  const fs::path root("joint-tmmc");
  if (fs::exists(root)) throw std::runtime_error("Joint ParallelTMMC requires a fresh joint-tmmc directory");
  TransitionMatrixMultidimensional matrix = std::move(*reader.systems.front().tmmc.joint);
  const JointPair initialCounts{reader.systems.front().numberOfIntegerMoleculesPerComponent.at(0),
                                reader.systems.front().numberOfIntegerMoleculesPerComponent.at(1)};
  const std::array<std::string, 2> componentNames{reader.systems.front().components[0].name,
                                                  reader.systems.front().components[1].name};
  if (componentNames[0].empty() || componentNames[1].empty() || componentNames[0] == componentNames[1])
    throw std::invalid_argument("Joint ParallelTMMC requires two distinct non-empty component names");
  for (const auto& name : componentNames)
    if (caseInSensStringCompare(name, "SimulationBox") || caseInSensStringCompare(name, "Velocities"))
      throw std::invalid_argument("Joint ParallelTMMC component names cannot use reserved restart keys");
  const bool mobileHost =
      (reader.systems.front().framework.has_value() && reader.systems.front().framework->hasMobileAtoms()) ||
      static_cast<bool>(reader.systems.front().uffHost);
  const bool tetheredProtons = std::ranges::any_of(
      reader.systems.front().components, [](const Component& c) { return !c.tetheredProtonHopSiteGroups.empty(); });
  // Free the coordinator's System (including any MBX/CUDA context) before spawning worker processes.
  reader.systems.clear();
  reader.systems.shrink_to_fit();
  const auto count = reader.jointTMMCWalkers;
  const std::uint64_t seed = reader.randomSeed.value_or(std::random_device{}());
  // Only the command-line driver can replicate a self-contained input directory.
  std::ifstream source("simulation.json");
  nlohmann::basic_json<nlohmann::raspa_map> input = nlohmann::json::parse(source);
  if (!input.contains("JointTMMCCenterBias")) input["JointTMMCCenterBias"] = true;
  if (dispatchJointGrid(reader, matrix, initialCounts, mobileHost, tetheredProtons, input, root, seed)) return;
  if (!fs::create_directory(root)) throw std::runtime_error("Joint ParallelTMMC requires a fresh joint-tmmc directory");
  input.erase("JointTMMCWalkers");
  input["SimulationType"] = "MonteCarloTransitionMatrix";
  input["NumberOfThreads"] = 1;
  input["WriteBinaryRestartEvery"] = 0;
  const auto devices = visibleCudaDevices();
  const bool topCoordinator = std::getenv("RASPA_JOINT_TMMC_WORKER") == nullptr;
  std::vector<JointWorker> workers(count);
  nlohmann::json report;
  report["seed"] = seed;
  report["equilibration_cycles"] = reader.numberOfEquilibrationCycles;
  report["production_cycles_per_walker"] = reader.numberOfProductionCycles;
  report["equilibrium_established"] = false;
  report["states"] = matrix.totalNumberOfStates;
  report["lower"] = matrix.minMacrostate;
  report["upper"] = matrix.maxMacrostate;
  report["axes"] = matrix.componentIds;
  report["estimator"] = "visits times exp(-bias), normalized on visited support";
  report["component_names"] = {componentNames[0], componentNames[1]};
  const auto start = std::chrono::steady_clock::now();
  for (std::size_t i = 0; i < count; ++i)
  {
    const auto dir = root / std::format("walker-{}", i);
    if (!fs::create_directory(dir)) throw std::runtime_error("Walker directory already exists");
    const auto streamSeed = i == 0 ? seed : walkerSeed(seed, i);
    input["RandomSeed"] = streamSeed;
    writeJointInput(dir, input);
    const std::string device = devices.empty() ? "" : devices[i % devices.size()];
    workers[i].start(dir, device, true, topCoordinator, !topCoordinator && std::getenv("RASPA_JOINT_TMMC_CAPTURE"));
    report["walkers"].push_back({{"index", i}, {"pid", workers[i].pid}, {"seed", streamSeed}, {"device", device}});
    std::cout << std::format("Joint ParallelTMMC walker {} pid {} seed {}\n", i, workers[i].pid, streamSeed)
              << std::flush;
  }
  // Sum fresh interval counts before any non-linear update. Each walker and the coordinator
  // run the same ND update once. Never average walker log probabilities or adaptive weights.
  for (std::size_t round = 1; round <= reader.numberOfEquilibrationCycles / matrix.sampleTMMCEvery; ++round)
  {
    if (GracefulShutdown::requested()) throw std::runtime_error("Joint ParallelTMMC interrupted by termination signal");
    const auto cycle = round * matrix.sampleTMMCEvery;
    for (auto& walker : workers)
    {
      walker.expect(cycle);
      addFromWorker(walker.socket, matrix.histogram);
    }
    report["equilibration_interval_visits"].push_back(
        std::accumulate(matrix.histogram.begin(), matrix.histogram.end(), std::size_t{0}));
    for (auto& walker : workers) jointVector(walker.socket, matrix.histogram, true);
    matrix.adjustBias(cycle);
    std::cout << "Joint bias synchronized at cycle " << cycle << std::endl;
  }
  matrix.startProduction();
  const std::size_t expectedStepsPerWalker =
      reader.jointTMMCStepsPerCycle ? reader.numberOfProductionCycles * reader.jointTMMCStepsPerCycle : 0uz;
  for (std::size_t i = 0; i < count; ++i)
  {
    if (GracefulShutdown::requested()) throw std::runtime_error("Joint ParallelTMMC interrupted by termination signal");
    auto& worker = workers[i];
    worker.expect(0);
    std::size_t steps{};
    jointIO(worker.socket, &steps, sizeof(steps), false);
    std::vector<double> bias(matrix.bias.size());
    jointVector(worker.socket, bias, false);
    if (bias != matrix.bias || !steps || (expectedStepsPerWalker && steps != expectedStepsPerWalker))
      throw std::runtime_error("Missing production or inconsistent frozen bias");
    addFromWorker(worker.socket, matrix.overallHistogram);
    addFromWorker(worker.socket, matrix.cmatrix);
    addFromWorker(worker.socket, matrix.sumPotentialEnergy);
    matrix.numberOfUpdates += steps;
    report["walkers"][i]["visits"] = steps;
  }
  for (auto& worker : workers) worker.join();
  const auto visits = std::accumulate(matrix.overallHistogram.begin(), matrix.overallHistogram.end(), std::size_t{0});
  if (visits != matrix.numberOfUpdates || visits == 0) throw std::runtime_error("Joint ParallelTMMC lost visits");
  matrix.recomputeProductionLnPi();
  report["visits"] = visits;
  // Coverage is a diagnostic only. Nothing here asserts that unvisited phases have zero probability.
  for (std::size_t k = 0; k < matrix.numberOfComponents; ++k)
  {
    auto lo = matrix.maxMacrostate[k], hi = matrix.minMacrostate[k];
    std::size_t lowerVisits = 0, upperVisits = 0;
    double conditionalMean = 0.0;
    for (std::size_t state = 0; state < matrix.totalNumberOfStates; ++state)
    {
      const auto n = matrix.overallHistogram[state];
      if (!n) continue;
      const auto value = matrix.minMacrostate[k] + (state / matrix.strides[k]) % matrix.numberOfStates[k];
      lo = std::min(lo, value);
      hi = std::max(hi, value);
      if (value == matrix.minMacrostate[k]) lowerVisits += n;
      if (value == matrix.maxMacrostate[k]) upperVisits += n;
      conditionalMean += static_cast<double>(value) * std::exp(matrix.lnpi[state]);
    }
    report["coverage"].push_back({{"min_seen", lo},
                                  {"max_seen", hi},
                                  {"lower_visits", lowerVisits},
                                  {"upper_visits", upperVisits},
                                  {"mean_on_visited_support", conditionalMean}});
  }
  report["visited_states"] = std::ranges::count_if(matrix.overallHistogram, [](auto n) { return n != 0; });
  report["bias_updates"] = matrix.numberOfComputes;
  report["wall_seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  matrix.writeStatistics((root / "matrix.tmp").string());
  fs::rename(root / "matrix.tmp", root / "tmmc_statistics.txt");
  std::ofstream result(root / "summary.tmp");
  result.exceptions(std::ios::failbit | std::ios::badbit);
  result << report.dump(2) << '\n';
  result.close();
  fs::rename(root / "summary.tmp", root / "summary.json");
  std::cout << "Joint ParallelTMMC complete, pooled visits " << visits << std::endl;
#endif
}
