module;

export module threadpool;

import std;

import available_cores;

// https://github.com/DeveloperPaul123/thread-pool
namespace ThreadPool
{
/**
 * @brief Simple concept for the Lockable and Basic Lockable types as defined by the C++
 * standard.
 * @details See https://en.cppreference.com/w/cpp/named_req/Lockable and
 * https://en.cppreference.com/w/cpp/named_req/BasicLockable for details.
 */
template <typename Lock>
concept is_lockable = requires(Lock &&lock) {
  lock.lock();
  lock.unlock();
  { lock.try_lock() } -> std::convertible_to<bool>;
};

template <typename T, typename Lock = std::mutex>
  requires is_lockable<Lock>
class thread_safe_queue
{
 public:
  using value_type = T;
  using size_type = typename std::deque<T>::size_type;

  thread_safe_queue() = default;

  void push_back(T &&value)
  {
    std::scoped_lock lock(mutex_);
    data_.push_back(std::forward<T>(value));
  }

  void push_front(T &&value)
  {
    std::scoped_lock lock(mutex_);
    data_.push_front(std::forward<T>(value));
  }

  [[nodiscard]] bool empty() const
  {
    std::scoped_lock lock(mutex_);
    return data_.empty();
  }

  [[nodiscard]] std::optional<T> pop_front()
  {
    std::scoped_lock lock(mutex_);
    if (data_.empty()) return std::nullopt;

    auto front = std::move(data_.front());
    data_.pop_front();
    return front;
  }

  [[nodiscard]] std::optional<T> pop_back()
  {
    std::scoped_lock lock(mutex_);
    if (data_.empty()) return std::nullopt;

    auto back = std::move(data_.back());
    data_.pop_back();
    return back;
  }

  [[nodiscard]] std::optional<T> steal()
  {
    std::scoped_lock lock(mutex_);
    if (data_.empty()) return std::nullopt;

    auto back = std::move(data_.back());
    data_.pop_back();
    return back;
  }

  void rotate_to_front(const T &item)
  {
    std::scoped_lock lock(mutex_);
    auto iter = std::find(data_.begin(), data_.end(), item);

    if (iter != data_.end())
    {
      std::ignore = data_.erase(iter);
    }

    data_.push_front(item);
  }

  [[nodiscard]] std::optional<T> copy_front_and_rotate_to_back()
  {
    std::scoped_lock lock(mutex_);

    if (data_.empty()) return std::nullopt;

    auto front = data_.front();
    data_.pop_front();

    data_.push_back(front);

    return front;
  }

 private:
  std::deque<T> data_{};
  mutable Lock mutex_{};
};
}  // namespace ThreadPool

export namespace ThreadPool
{
namespace details
{

#ifdef __cpp_lib_move_only_function
using default_function_type = std::move_only_function<void()>;
#else
using default_function_type = std::function<void()>;
#endif
}  // namespace details

enum class ThreadingType : std::size_t
{
  Serial = 0,
  ThreadPool = 1
};

template <typename FunctionType = details::default_function_type, typename ThreadType = std::jthread>
  requires std::invocable<FunctionType> && std::is_same_v<void, std::invoke_result_t<FunctionType>>
class ThreadPool
{
 public:
  // singleton added
  inline static ThreadPool<details::default_function_type, std::jthread> &instance()
  {
    static auto singleton = ThreadPool();
    return singleton;
  }

  inline ThreadingType getThreadingType() { return threadingType; }

  inline std::size_t getThreadCount() { return number_of_threads; }

  template <typename InitializationFunction = std::function<void(std::size_t)>>
    requires std::invocable<InitializationFunction, std::size_t> &&
             std::is_same_v<void, std::invoke_result_t<InitializationFunction, std::size_t>>
  void init(const std::size_t nthreads, ThreadingType threading_type)
  {
    if (threading_type != ThreadingType::ThreadPool)
    {
      // the workers of an earlier pool are stopped (after their tasks in flight) before the type they read
      // changes: left running, they idled for the rest of the program next to work done serially
      if (!threads_.empty()) stop_workers();
      threadingType = threading_type;
      number_of_threads = 0;
      return;
    }
    threadingType = threading_type;

    // the calling thread works too: the pool has one thread fewer than requested. Without any worker (one thread
    // requested, or a single core) the work is done serially instead; this comes before the running-pool check,
    // so that a pool started with more threads switches to serial when one thread is asked for later
    // with no number asked for: the cores this process may use, which under a queuing system are the cores of
    // the job and not those of the node
    const std::size_t requested = nthreads > 0 ? nthreads : AvailableCores::count();
    if (requested <= 1)
    {
      if (!threads_.empty()) stop_workers();
      threadingType = ThreadingType::Serial;
      number_of_threads = 0;
      return;
    }

    // Already running with the requested number of workers: nothing to start. With another number the workers are
    // stopped (after the tasks in flight) and started anew: the workers hold references into tasks_, which is rebuilt
    // only once none of them runs. Kept as they were, a later request for another number of threads was ignored.
    if (!threads_.empty())
    {
      if (threads_.size() == requested - 1)
      {
        number_of_threads = threads_.size();
        return;
      }
      stop_workers();
    }

    number_of_threads = requested - 1;
    tasks_ = std::deque<task_item>(number_of_threads);
    InitializationFunction init = [](std::size_t) {};
    std::size_t current_id = 0;
    for (std::size_t i = 0; i < number_of_threads; ++i)
    {
      priority_queue_.push_back(std::size_t(current_id));
      try
      {
        threads_.emplace_back(
            [&, id = current_id, init](const std::stop_token &stop_tok)
            {
              worker_of_ = this;
              init(id);
              do
              {
                // wait until signaled
                tasks_[id].signal.acquire();
                bool consumedPermit = true;

                do
                {
                  // invoke the task
                  while (auto task = tasks_[id].tasks.pop_front())
                  {
                    if (!consumedPermit) (void)tasks_[id].signal.try_acquire();
                    consumedPermit = false;
                    unassigned_tasks_.fetch_sub(1, std::memory_order_release);
                    try
                    {
                      std::invoke(std::move(task.value()));
                    }
                    catch (...)
                    {
                    }
                    // a task that throws is finished too, or wait_for_tasks() would block forever
                    task_completed();
                  }

                  // try to steal a task
                  for (std::size_t j = 1; j < tasks_.size(); ++j)
                  {
                    const std::size_t index = (id + j) % tasks_.size();
                    if (auto task = tasks_[index].tasks.steal())
                    {
                      // steal a task
                      unassigned_tasks_.fetch_sub(1, std::memory_order_release);
                      // and the permit it was enqueued with, if it is still there: left behind, it woke the
                      // owner of the queue for a task that was gone, once for every task stolen from it. (Taken
                      // only after the task: a queue never holds a task without a permit for its owner. Where
                      // the owner has the permit already, or it is not released yet, there is none to take.)
                      (void)tasks_[index].signal.try_acquire();
                      try
                      {
                        std::invoke(std::move(task.value()));
                      }
                      catch (...)
                      {
                      }
                      task_completed();
                      // stop stealing once we have invoked a stolen task
                      break;
                    }
                  }
                  // check if there are any unassigned tasks before rotating to the
                  // front and waiting for more work
                } while (unassigned_tasks_.load(std::memory_order_acquire) > 0);

                priority_queue_.rotate_to_front(id);
                // Completion of the last in-flight task is signalled in task_completed(); nothing to do here.

              } while (!stop_tok.stop_requested());
            });
        // increment the thread id
        ++current_id;
      }
      catch (...)
      {
        // a thread could not be started: stop adding workers. tasks_ is left at its size, because the workers
        // already running read it in their stealing loop (the queues without a worker never receive a task, since
        // only ids in the priority queue are dispatched to); the id just pushed is still at the back of the queue
        std::ignore = priority_queue_.pop_back();
        break;
      }
    }
    number_of_threads = threads_.size();
    if (number_of_threads == 0) threadingType = ThreadingType::Serial;
  }

  ~ThreadPool() { stop_workers(); }

  /// thread pool is non-copyable
  ThreadPool(const ThreadPool &) = delete;
  ThreadPool &operator=(const ThreadPool &) = delete;

  /**
   * @brief Enqueue a task into the thread pool that returns a result.
   * @details Note that task execution begins once the task is enqueued.
   * @tparam Function An invokable type.
   * @tparam Args Argument parameter pack
   * @tparam ReturnType The return type of the Function
   * @param f The callable function
   * @param args The parameters that will be passed (copied) to the function.
   * @return A std::future<ReturnType> that can be used to retrieve the returned value.
   */
  // (the function is called through std::invoke, which is what the constraint asks for: called as func(args...),
  // a pointer to a member function with its object met the constraint and did not compile)
  template <typename Function, typename... Args, typename ReturnType = std::invoke_result_t<Function &&, Args &&...>>
    requires std::invocable<Function, Args...>
  [[nodiscard]] std::future<ReturnType> enqueue(Function f, Args... args)
  {
#ifdef __cpp_lib_move_only_function
    // we can do this in C++23 because we now have support for move only functions
    std::promise<ReturnType> promise;
    auto future = promise.get_future();
    auto task = [func = std::move(f), ... largs = std::move(args), promise = std::move(promise)]() mutable
    {
      try
      {
        if constexpr (std::is_same_v<ReturnType, void>)
        {
          std::invoke(func, largs...);
          promise.set_value();
        }
        else
        {
          promise.set_value(std::invoke(func, largs...));
        }
      }
      catch (...)
      {
        promise.set_exception(std::current_exception());
      }
    };
    enqueue_task(std::move(task));
    return future;
#else
    /*
     * use shared promise here so that we don't break the promise later (until C++23)
     *
     * with C++23 we can do the following:
     *
     * std::promise<ReturnType> promise;
     * auto future = promise.get_future();
     * auto task = [func = std::move(f), ...largs = std::move(args),
                      promise = std::move(promise)]() mutable {...};
     */
    // (mutable, as the task of the other branch is: without it the function and its arguments are const inside,
    // and a function whose call operator is not, a mutable lambda for one, did not compile on a library without
    // std::move_only_function)
    auto shared_promise = std::make_shared<std::promise<ReturnType>>();
    auto task = [func = std::move(f), ... largs = std::move(args), promise = shared_promise]() mutable
    {
      try
      {
        if constexpr (std::is_same_v<ReturnType, void>)
        {
          std::invoke(func, largs...);
          promise->set_value();
        }
        else
        {
          promise->set_value(std::invoke(func, largs...));
        }
      }
      catch (...)
      {
        promise->set_exception(std::current_exception());
      }
    };

    // get the future before enqueuing the task
    auto future = shared_promise->get_future();
    // enqueue the task
    enqueue_task(std::move(task));
    return future;
#endif
  }

  /**
   * @brief Enqueue a task to be executed in the thread pool that returns void.
   * @tparam Function An invokable type.
   * @tparam Args Argument parameter pack for Function
   * @param func The callable to be executed
   * @param args Arguments that will be passed to the function.
   */
  template <typename Function, typename... Args>
    requires std::invocable<Function, Args...> && std::is_same_v<void, std::invoke_result_t<Function &&, Args &&...>>
  void enqueue_detach(Function &&func, Args &&...args)
  {
    enqueue_task(std::move(
        [f = std::forward<Function>(func), ... largs = std::forward<Args>(args)]() mutable -> decltype(auto)
        {
          // suppress exceptions
          try
          {
            std::invoke(f, largs...);
          }
          catch (...)
          {
          }
        }));
  }

  [[nodiscard]] auto size() const { return threads_.size(); }

  /**
   * @brief Wait for all tasks to finish.
   * @details This function will block until all tasks have been completed.
   */
  void wait_for_tasks()
  {
    // the task that calls it is in flight itself: a worker would wait for its own end
    if (worker_of_ == this) throw std::logic_error("ThreadPool: wait_for_tasks() called from a task of the pool");
    // Block while any task is still in flight. Waiting on the counter itself (rather than a
    // semaphore released by the workers) cannot leave a stale permit behind: a wake-up is only
    // meaningful if the counter actually changed, and the loop re-checks it.
    for (auto in_flight = in_flight_tasks_.load(std::memory_order_acquire); in_flight > 0;
         in_flight = in_flight_tasks_.load(std::memory_order_acquire))
    {
      in_flight_tasks_.wait(in_flight, std::memory_order_acquire);
    }
  }

 private:
  ThreadPool() : tasks_() {};

  /// Waits for the tasks in flight and stops and joins every worker.
  void stop_workers()
  {
    wait_for_tasks();
    for (std::size_t i = 0; i < threads_.size(); ++i)
    {
      threads_[i].request_stop();
      tasks_[i].signal.release();
      threads_[i].join();
    }
    threads_.clear();
    while (priority_queue_.pop_front().has_value())
    {
    }
  }

  /// Set on the threads of the pool: a task they enqueue runs at once on the same thread. Queued, a task that waits
  /// for the tasks it enqueued (a nested parallel loop, a future it gets) blocked a worker that its own tasks may need,
  /// and with a single worker it waited for itself forever.
  /// (The pool the thread works for, not a flag for all pools: a task of one pool that used a second pool was taken
  /// for a worker of that one as well, and its wait for the tasks it had given it was refused as a wait for itself.)
  static inline thread_local const ThreadPool *worker_of_{nullptr};

  std::size_t number_of_threads{0};
  ThreadingType threadingType{ThreadingType::Serial};

  /// Marks one in-flight task as finished and wakes wait_for_tasks() when it was the last one.
  void task_completed()
  {
    if (in_flight_tasks_.fetch_sub(1, std::memory_order_acq_rel) == 1)
    {
      in_flight_tasks_.notify_all();
    }
  }

  template <typename Function>
  void enqueue_task(Function &&f)
  {
    // a serial pool runs the task on the calling thread, so that it is not dropped and its promise is kept (a
    // dropped task made the future throw broken_promise); the workers of a pool switched to serial afterwards
    // (they cannot be stopped while running) receive no more work
    std::optional<std::size_t> i_opt{};
    if (threadingType == ThreadingType::ThreadPool && worker_of_ != this)
      i_opt = priority_queue_.copy_front_and_rotate_to_back();
    if (!i_opt.has_value())
    {
      std::invoke(std::forward<Function>(f));
      return;
    }
    auto i = *(i_opt);
    unassigned_tasks_.fetch_add(1, std::memory_order_relaxed);
    in_flight_tasks_.fetch_add(1, std::memory_order_relaxed);
    try
    {
      tasks_[i].tasks.push_back(std::forward<Function>(f));
    }
    catch (...)
    {
      // not queued (an allocation failed): not to be waited for, or wait_for_tasks() and the destructor never return
      unassigned_tasks_.fetch_sub(1, std::memory_order_relaxed);
      task_completed();
      throw;
    }
    tasks_[i].signal.release();
  }

  // one per worker, each on its own cache lines: a worker's queue and semaphore are not falsely shared with its
  // neighbour's
  struct alignas(128) task_item
  {
    thread_safe_queue<FunctionType> tasks{};
    // one permit per enqueued task (and one for the shutdown): a binary semaphore may not be released again
    // while it still holds its permit, which happened whenever tasks were queued faster than the worker woke
    std::counting_semaphore<> signal{0};
  };

  std::vector<ThreadType> threads_;
  std::deque<task_item> tasks_;
  thread_safe_queue<std::size_t> priority_queue_;
  // modified on every enqueue and every completion from different threads: kept on separate cache lines
  alignas(128) std::atomic_int_fast64_t unassigned_tasks_{};
  alignas(128) std::atomic_int_fast64_t in_flight_tasks_{};
};

/**
 * @example mandelbrot/source/main.cpp
 * Example showing how to use thread pool with tasks that return a value. Outputs a PPM image of
 * a mandelbrot.
 */
}  // namespace ThreadPool
