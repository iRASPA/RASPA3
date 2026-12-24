// Some standard libraries implement barrier arrivals in an uninstrumented
// binary. Expose just those edges to TSan. The phase release and wait are
// already visible to it. Every arriving worker owns a distinct token.
#if defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define RASPA_WALKER_TSAN
#endif
#endif
#if defined(__SANITIZE_THREAD__) && !defined(RASPA_WALKER_TSAN)
#define RASPA_WALKER_TSAN
#endif
#ifdef RASPA_WALKER_TSAN
extern "C" void __tsan_acquire(void*);
extern "C" void __tsan_release(void*);
#endif

namespace
{
struct WalkerNoCompletion
{
  void operator()() const noexcept {}
};

template <typename Completion = WalkerNoCompletion>
class WalkerBarrier
{
#ifdef RASPA_WALKER_TSAN
  std::vector<int> tokens;

  struct Observer
  {
    std::vector<int>& arrivals;
    Completion complete;
    void operator()() noexcept
    {
      for (auto& token : arrivals) __tsan_acquire(&token);
      complete();
    }
  };
  std::barrier<Observer> barrier;
#else
  std::barrier<Completion> barrier;
#endif

 public:
  explicit WalkerBarrier(std::size_t count, Completion complete = {})
#ifdef RASPA_WALKER_TSAN
      : tokens(count), barrier(static_cast<std::ptrdiff_t>(count), Observer{tokens, complete})
#else
      : barrier(static_cast<std::ptrdiff_t>(count), complete)
#endif
  {
  }

  void wait([[maybe_unused]] std::size_t worker)
  {
#ifdef RASPA_WALKER_TSAN
    __tsan_release(&tokens[worker]);
#endif
    barrier.arrive_and_wait();
  }

  void drop() { barrier.arrive_and_drop(); }
};
}  // namespace
#undef RASPA_WALKER_TSAN
