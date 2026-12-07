#include <gtest/gtest.h>

import std;

import threadpool;

// Several threads handing work to the one pool of the process at the same time: the replica threads of the parallel
// tempering drivers do so today, and two simulations of one library process would. Each caller waits for the futures
// of its own tasks only, so it must get back exactly its own results however the tasks of the others interleave with
// them in the queues, and no caller may be left waiting for a task that no worker takes.
//
// The pool is a singleton that cannot be put back the way it was found, so the threaded tests run in a process of
// their own (a death test), which starts a pool and is left to die with it. A watchdog ends that process when the
// threads have not finished in time: a lost wake-up shows as a hang, not as a wrong number.

namespace
{

using Pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>;

constexpr std::size_t callers = 8;
constexpr std::size_t rounds = 2000;
constexpr std::size_t tasksPerRound = 3;

void startWatchdog()
{
  std::thread(
      []
      {
        std::this_thread::sleep_for(std::chrono::seconds(60));
        std::fputs("the callers of the pool never finished\n", stderr);
        std::_Exit(3);
      })
      .detach();
}

[[noreturn]] void exitWith(const char* fault)
{
  if (fault != nullptr)
  {
    std::fputs(fault, stderr);
    std::fputs("\n", stderr);
    std::_Exit(2);
  }
  std::_Exit(0);
}

// Every caller enqueues 'tasksPerRound' tasks per round, each returning a number only that caller, round and task
// produce, and checks what its futures give back. Returns the fault, or nullptr.
const char* concurrentCallersFault()
{
  std::atomic<bool> wrongResult{false};
  std::atomic<std::size_t> completed{0};
  std::latch start(static_cast<std::ptrdiff_t>(callers));
  {
    std::vector<std::jthread> threads;
    for (std::size_t caller = 0; caller < callers; ++caller)
    {
      threads.emplace_back(
          [&, caller]
          {
            Pool& pool = Pool::instance();
            start.arrive_and_wait();
            for (std::size_t round = 0; round < rounds; ++round)
            {
              std::array<std::future<std::size_t>, tasksPerRound> pending;
              for (std::size_t task = 0; task < tasksPerRound; ++task)
              {
                pending[task] =
                    pool.enqueue([caller, round, task] { return (caller * rounds + round) * tasksPerRound + task; });
              }
              for (std::size_t task = 0; task < tasksPerRound; ++task)
              {
                if (pending[task].get() != (caller * rounds + round) * tasksPerRound + task) wrongResult = true;
              }
              ++completed;
            }
          });
    }
  }
  if (wrongResult) return "a caller got back a result that was not its own";
  if (completed != callers * rounds) return "a round of a caller did not complete";
  return nullptr;
}

[[noreturn]] void runConcurrentCallersAndExit()
{
  Pool::instance().init(4, ThreadPool::ThreadingType::ThreadPool);
  startWatchdog();
  exitWith(concurrentCallersFault());
}

// The same callers inside a registered run, while another thread keeps asking for other numbers of threads: the
// requests are refused, and the workers are never restarted under the callers.
[[noreturn]] void runCallersNextToRestartRequestsAndExit()
{
  Pool& pool = Pool::instance();
  startWatchdog();
  const char* fault = nullptr;
  {
    const Pool::Run run(pool, 4, ThreadPool::ThreadingType::ThreadPool);
    std::atomic<bool> stop{false};
    std::atomic<bool> restartAccepted{false};
    std::jthread restarter(
        [&]
        {
          for (std::size_t n = 2; !stop; n = n % 6 + 2)
          {
            if (n != 4 && pool.init(n, ThreadPool::ThreadingType::ThreadPool)) restartAccepted = true;
            if (pool.init(1, ThreadPool::ThreadingType::Serial)) restartAccepted = true;
          }
        });
    fault = concurrentCallersFault();
    stop = true;
    restarter.join();
    if (fault == nullptr && restartAccepted) fault = "the pool accepted another number of threads during a run";
    if (fault == nullptr && pool.getThreadCount() != 3uz) fault = "the pool of the run changed its number of threads";
  }
  exitWith(fault);
}

}  // namespace

TEST(threadpool_death, concurrent_callers_each_get_back_their_own_results)
{
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runConcurrentCallersAndExit(), ::testing::ExitedWithCode(0), "");
}

TEST(threadpool_death, a_run_is_not_restarted_under_its_callers)
{
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(runCallersNextToRestartRequestsAndExit(), ::testing::ExitedWithCode(0), "");
}

// Runs one after another each get the pool they ask for; a run started next to another shares the pool as it is.
TEST(threadpool_death, a_registered_run_holds_the_pool_and_releases_it_at_its_end)
{
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  EXPECT_EXIT(
      {
        Pool& pool = Pool::instance();
        const char* fault = nullptr;
        {
          const Pool::Run first(pool, 3, ThreadPool::ThreadingType::ThreadPool);
          if (!first.configured || pool.getThreadCount() != 2uz) fault = "the first run did not get its pool";
          // the number the pool already has is no change and is accepted
          if (fault == nullptr && !pool.init(3, ThreadPool::ThreadingType::ThreadPool))
            fault = "the running number of threads was refused";
          if (fault == nullptr && pool.init(5, ThreadPool::ThreadingType::ThreadPool))
            fault = "another number of threads was accepted during a run";
          if (fault == nullptr && pool.init(1, ThreadPool::ThreadingType::Serial))
            fault = "serial work was accepted during a run";
          {
            const Pool::Run second(pool, 6, ThreadPool::ThreadingType::ThreadPool);
            if (fault == nullptr && second.configured) fault = "a second run claimed the pool it asked for";
            if (fault == nullptr && pool.getThreadCount() != 2uz) fault = "a second run restarted the pool";
          }
          if (fault == nullptr && pool.init(5, ThreadPool::ThreadingType::ThreadPool))
            fault = "the first run stopped holding the pool when the second ended";
        }
        if (fault == nullptr && !pool.init(5, ThreadPool::ThreadingType::ThreadPool))
          fault = "the pool was still held after every run had ended";
        if (fault == nullptr && pool.getThreadCount() != 4uz) fault = "the pool did not restart after the runs";
        {
          const Pool::Run serial(pool, 1, ThreadPool::ThreadingType::Serial);
          if (fault == nullptr && (!serial.configured || pool.getThreadingType() != ThreadPool::ThreadingType::Serial))
            fault = "a serial run did not get serial work";
        }
        exitWith(fault);
      },
      ::testing::ExitedWithCode(0), "");
}
