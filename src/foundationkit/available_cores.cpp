module;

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
#endif

module available_cores;

import std;

std::optional<std::size_t> AvailableCores::parseCount(std::string_view text)
{
  const auto isBlank = [](char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; };

  // the first entry of a comma-separated list
  text = text.substr(0, text.find(','));
  while (!text.empty() && isBlank(text.front())) text.remove_prefix(1);
  while (!text.empty() && isBlank(text.back())) text.remove_suffix(1);
  if (text.empty()) return std::nullopt;

  std::size_t value{};
  const char* const last = text.data() + text.size();
  const auto [end, error] = std::from_chars(text.data(), last, value);
  if (error != std::errc{} || end != last || value == 0) return std::nullopt;
  return value;
}

std::optional<std::size_t> AvailableCores::affinityCount()
{
#if defined(_WIN32)
  // A process that spans several processor groups (machines of more than 64 logical cores) reports an empty mask:
  // there is no count then and the hardware count stands.
  DWORD_PTR processMask = 0;
  DWORD_PTR systemMask = 0;
  if (GetProcessAffinityMask(GetCurrentProcess(), &processMask, &systemMask) == 0 || processMask == 0)
  {
    return std::nullopt;
  }
  return static_cast<std::size_t>(std::popcount(static_cast<unsigned long long>(processMask)));
#elif defined(__linux__)
  // The fixed cpu_set_t holds 1024 cores and the call fails on a machine with more: the set is allocated, and
  // doubled until the kernel accepts its size.
  for (std::size_t capacity = 1024; capacity <= 1048576; capacity *= 2)
  {
    cpu_set_t* set = CPU_ALLOC(capacity);
    if (set == nullptr) return std::nullopt;
    const std::size_t bytes = CPU_ALLOC_SIZE(capacity);
    CPU_ZERO_S(bytes, set);
    if (sched_getaffinity(0, bytes, set) == 0)
    {
      const int cores = CPU_COUNT_S(bytes, set);
      CPU_FREE(set);
      if (cores <= 0) return std::nullopt;
      return static_cast<std::size_t>(cores);
    }
    CPU_FREE(set);
  }
  return std::nullopt;
#else
  return std::nullopt;
#endif
}

std::optional<std::size_t> AvailableCores::environmentCount()
{
  std::optional<std::size_t> result{};
  for (const std::string_view name : environmentVariables)
  {
    const char* const value = std::getenv(std::string(name).c_str());
    if (value == nullptr) continue;
    if (const std::optional<std::size_t> cores = parseCount(value))
    {
      result = result ? std::min(*result, *cores) : *cores;
    }
  }
  return result;
}

std::size_t AvailableCores::smallest(std::size_t hardware, std::optional<std::size_t> affinity,
                                     std::optional<std::size_t> environment)
{
  // hardware_concurrency() is zero where the count is not known
  std::size_t result = hardware;
  for (const std::optional<std::size_t> candidate : {affinity, environment})
  {
    if (candidate && *candidate > 0) result = result == 0 ? *candidate : std::min(result, *candidate);
  }
  return std::max<std::size_t>(1, result);
}

std::size_t AvailableCores::count()
{
  return smallest(std::thread::hardware_concurrency(), affinityCount(), environmentCount());
}
