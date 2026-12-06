#include <gtest/gtest.h>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#elif defined(__linux__)
#include <sched.h>
#include <stdlib.h>
#else
#include <stdlib.h>
#endif

import std;

import available_cores;

namespace
{
// Sets an environment variable for the life of the object and puts back what was there.
class ScopedEnvironment
{
 public:
  ScopedEnvironment(std::string variable, const char* value) : name(std::move(variable))
  {
    if (const char* old = std::getenv(name.c_str())) previous = std::string(old);
    set(value);
  }
  ~ScopedEnvironment() { set(previous ? previous->c_str() : nullptr); }
  ScopedEnvironment(const ScopedEnvironment&) = delete;
  ScopedEnvironment& operator=(const ScopedEnvironment&) = delete;

 private:
  void set(const char* value)
  {
#if defined(_WIN32)
    _putenv_s(name.c_str(), value == nullptr ? "" : value);
#else
    if (value == nullptr)
    {
      unsetenv(name.c_str());
    }
    else
    {
      setenv(name.c_str(), value, 1);
    }
#endif
  }

  std::string name;
  std::optional<std::string> previous{};
};

// Every variable that is read, cleared, so that the machine the tests run on (a job of a queuing system, a shell
// with OMP_NUM_THREADS set) does not decide their outcome.
std::vector<std::unique_ptr<ScopedEnvironment>> clearedEnvironment()
{
  std::vector<std::unique_ptr<ScopedEnvironment>> cleared;
  for (const std::string_view name : AvailableCores::environmentVariables)
  {
    cleared.push_back(std::make_unique<ScopedEnvironment>(std::string(name), nullptr));
  }
  return cleared;
}
}  // namespace

// The value of a variable is a count only when it is a positive integer, alone or first in a list.
TEST(available_cores, a_count_is_read_from_a_positive_integer_only)
{
  EXPECT_EQ(AvailableCores::parseCount("8"), std::optional<std::size_t>{8});
  EXPECT_EQ(AvailableCores::parseCount("  16 \n"), std::optional<std::size_t>{16});
  EXPECT_EQ(AvailableCores::parseCount("8,2"), std::optional<std::size_t>{8});

  EXPECT_EQ(AvailableCores::parseCount(""), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("   "), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("0"), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("-4"), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("four"), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("8(x2)"), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("4.5"), std::nullopt);
  EXPECT_EQ(AvailableCores::parseCount("99999999999999999999999999"), std::nullopt);
}

// A source that is absent does not count, one that is present can only lower the result, and the result is
// never below one.
TEST(available_cores, the_smallest_present_count_is_taken)
{
  EXPECT_EQ(AvailableCores::smallest(64, std::nullopt, std::nullopt), 64uz);
  EXPECT_EQ(AvailableCores::smallest(64, 8, std::nullopt), 8uz);
  EXPECT_EQ(AvailableCores::smallest(64, std::nullopt, 4), 4uz);
  EXPECT_EQ(AvailableCores::smallest(64, 8, 4), 4uz);
  EXPECT_EQ(AvailableCores::smallest(64, 8, 128), 8uz);
  EXPECT_EQ(AvailableCores::smallest(8, 64, 128), 8uz);

  // hardware_concurrency() is zero where the count is not known
  EXPECT_EQ(AvailableCores::smallest(0, std::nullopt, std::nullopt), 1uz);
  EXPECT_EQ(AvailableCores::smallest(0, 8, std::nullopt), 8uz);
  EXPECT_EQ(AvailableCores::smallest(0, 8, 4), 4uz);
}

// The allocation of a queuing system is read from the environment, the smallest where several are set, and a
// value that is no count is passed over.
TEST(available_cores, the_environment_gives_the_allocation_of_the_job)
{
  const auto cleared = clearedEnvironment();
  EXPECT_EQ(AvailableCores::environmentCount(), std::nullopt);

  {
    const ScopedEnvironment slurm("SLURM_CPUS_PER_TASK", "6");
    EXPECT_EQ(AvailableCores::environmentCount(), std::optional<std::size_t>{6});

    const ScopedEnvironment openmp("OMP_NUM_THREADS", "2,1");
    EXPECT_EQ(AvailableCores::environmentCount(), std::optional<std::size_t>{2});

    const ScopedEnvironment gridEngine("NSLOTS", "not a number");
    EXPECT_EQ(AvailableCores::environmentCount(), std::optional<std::size_t>{2});
  }

  for (const std::string_view name : AvailableCores::environmentVariables)
  {
    const ScopedEnvironment variable(std::string(name), "3");
    EXPECT_EQ(AvailableCores::environmentCount(), std::optional<std::size_t>{3}) << name;
  }
  EXPECT_EQ(AvailableCores::environmentCount(), std::nullopt);
}

// The count is at least one, never above the cores of the machine, and follows the environment down but not up.
TEST(available_cores, the_count_stays_within_the_machine)
{
  const auto cleared = clearedEnvironment();
  const std::size_t hardware = std::max(1u, std::thread::hardware_concurrency());
  const std::size_t unrestricted = AvailableCores::count();
  EXPECT_GE(unrestricted, 1uz);
  EXPECT_LE(unrestricted, hardware);

  {
    const ScopedEnvironment one("OMP_NUM_THREADS", "1");
    EXPECT_EQ(AvailableCores::count(), 1uz);
  }
  {
    const ScopedEnvironment many("SLURM_CPUS_PER_TASK", "1000000");
    EXPECT_EQ(AvailableCores::count(), unrestricted);
  }
}

// A process confined to some of the cores, as a queuing system confines a job, counts those cores and not the
// cores of the machine. macOS has no affinity mask to confine a process with.
TEST(available_cores, a_confined_process_counts_its_own_cores)
{
  const auto cleared = clearedEnvironment();
#if defined(_WIN32)
  DWORD_PTR processMask = 0;
  DWORD_PTR systemMask = 0;
  ASSERT_NE(GetProcessAffinityMask(GetCurrentProcess(), &processMask, &systemMask), 0);
  if (processMask == 0) GTEST_SKIP() << "the process spans several processor groups";
  ASSERT_EQ(AvailableCores::affinityCount(),
            std::optional<std::size_t>{static_cast<std::size_t>(std::popcount(static_cast<unsigned long long>(processMask)))});

  // the lowest core of the mask alone
  const DWORD_PTR single = processMask & (~processMask + 1);
  ASSERT_NE(SetProcessAffinityMask(GetCurrentProcess(), single), 0);
  EXPECT_EQ(AvailableCores::affinityCount(), std::optional<std::size_t>{1});
  EXPECT_EQ(AvailableCores::count(), 1uz);
  ASSERT_NE(SetProcessAffinityMask(GetCurrentProcess(), processMask), 0);
  EXPECT_EQ(AvailableCores::affinityCount(),
            std::optional<std::size_t>{static_cast<std::size_t>(std::popcount(static_cast<unsigned long long>(processMask)))});
#elif defined(__linux__)
  cpu_set_t original;
  CPU_ZERO(&original);
  if (sched_getaffinity(0, sizeof(original), &original) != 0) GTEST_SKIP() << "more cores than a cpu_set_t holds";
  const std::size_t allowed = static_cast<std::size_t>(CPU_COUNT(&original));
  ASSERT_EQ(AvailableCores::affinityCount(), std::optional<std::size_t>{allowed});

  // the lowest core of the mask alone
  int first = 0;
  while (first < CPU_SETSIZE && !CPU_ISSET(first, &original)) ++first;
  ASSERT_LT(first, CPU_SETSIZE);
  cpu_set_t single;
  CPU_ZERO(&single);
  CPU_SET(first, &single);
  ASSERT_EQ(sched_setaffinity(0, sizeof(single), &single), 0);
  EXPECT_EQ(AvailableCores::affinityCount(), std::optional<std::size_t>{1});
  EXPECT_EQ(AvailableCores::count(), 1uz);
  ASSERT_EQ(sched_setaffinity(0, sizeof(original), &original), 0);
  EXPECT_EQ(AvailableCores::affinityCount(), std::optional<std::size_t>{allowed});
#else
  EXPECT_EQ(AvailableCores::affinityCount(), std::nullopt);
#endif
}
