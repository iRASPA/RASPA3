module;

export module available_cores;

import std;

/**
 * \namespace AvailableCores
 * \brief The number of cores this process may use, which on a shared machine is not the number the machine has.
 *
 * std::thread::hardware_concurrency() counts the cores of the whole node. A job of a queuing system that was
 * given 8 cores of a 64-core node, and that starts 64 threads because no thread count was set, runs them all on
 * its 8 cores. The count here is the smallest of
 *
 *  - the cores the operating system lets this process run on: the affinity mask on Linux (sched_getaffinity)
 *    and on Windows (GetProcessAffinityMask). Slurm, PBS, LSF, Grid Engine, taskset, numactl and containers with
 *    a set of CPUs all confine a job through that mask, so no queuing system has to be recognised. macOS has no
 *    such mask.
 *  - the allocation the queuing system writes in the environment, for clusters that do not confine their jobs,
 *    and OMP_NUM_THREADS as the common way of a user to say how many threads a program may start.
 *  - std::thread::hardware_concurrency().
 *
 * The smallest is taken so that a source that is absent or wrong can only lower the count, never oversubscribe.
 * Only the count is settled here; pinning threads to cores is left to the queuing system.
 */
export namespace AvailableCores
{
/// The environment variables that are read, in the order they are read.
inline constexpr std::array<std::string_view, 7> environmentVariables{
    "SLURM_CPUS_PER_TASK",  // Slurm, with --cpus-per-task
    "SLURM_CPUS_ON_NODE",   // Slurm, the cores of the job on this node
    "NCPUS",                // PBS Professional
    "PBS_NP",               // Torque
    "NSLOTS",               // Grid Engine
    "LSB_DJOB_NUMPROC",     // LSF
    "OMP_NUM_THREADS"};

/**
 * \brief Reads a core count from the value of an environment variable.
 *
 * Takes a positive integer, with blanks around it, and the first number of a comma-separated list (the nested
 * levels of OMP_NUM_THREADS, "8,2"). Anything else, zero included, is no count.
 */
std::optional<std::size_t> parseCount(std::string_view text);

/// The number of cores in the affinity mask of this process; nothing where the system has no mask (macOS) or
/// the mask cannot be read.
std::optional<std::size_t> affinityCount();

/// The smallest count among the environment variables that hold one; nothing when none does.
std::optional<std::size_t> environmentCount();

/// The smallest of the hardware count and the counts that are present; at least one.
std::size_t smallest(std::size_t hardware, std::optional<std::size_t> affinity,
                     std::optional<std::size_t> environment);

/// The number of cores this process may use; at least one.
std::size_t count();
}  // namespace AvailableCores
