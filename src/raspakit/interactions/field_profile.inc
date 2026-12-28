// Optional per-thread breakdown for CPU field benchmarks. No clocks are read
// unless profiling is enabled. Keep the counters out of the checkpoint layout.
namespace
{
struct FieldProfile
{
  using Clock = std::chrono::steady_clock;
  const char* stage;
  Clock::duration elapsed{};
  std::size_t calls{};

  Clock::time_point start() const { return stage ? Clock::now() : Clock::time_point{}; }

  void finish(Clock::time_point begin)
  {
    if (!stage) return;
    elapsed += Clock::now() - begin;
    ++calls;
  }

  ~FieldProfile()
  {
    if (calls)
      std::println(std::cerr, "EwaldField {} {} {:.9f}", stage, calls, std::chrono::duration<double>(elapsed).count());
  }
};

const char* profileStage(const char* stage)
{
  static const bool enabled = std::getenv("RASPA_PROFILE_EWALD_FIELD") != nullptr;
  return enabled ? stage : nullptr;
}
}
