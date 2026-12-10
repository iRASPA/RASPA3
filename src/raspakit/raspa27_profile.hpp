#pragma once
// An external recorder may supply the hooks on ELF platforms.
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
extern "C" {
int raspa27_active() noexcept __attribute__((weak));
unsigned long long raspa27_enter(const char*) noexcept __attribute__((weak));
void raspa27_leave(unsigned long long) noexcept __attribute__((weak));
void raspa27_begin_cycle(unsigned long long) noexcept __attribute__((weak));
void raspa27_end_cycle(unsigned long long) noexcept __attribute__((weak));
void raspa27_begin_move(const char*) noexcept __attribute__((weak));
void raspa27_end_move() noexcept __attribute__((weak));
void raspa27_da(int) noexcept __attribute__((weak));
}
#else
inline constexpr int (*raspa27_active)() noexcept = nullptr;
inline constexpr unsigned long long (*raspa27_enter)(const char*) noexcept = nullptr;
inline constexpr void (*raspa27_leave)(unsigned long long) noexcept = nullptr;
inline constexpr void (*raspa27_begin_cycle)(unsigned long long) noexcept = nullptr;
inline constexpr void (*raspa27_end_cycle)(unsigned long long) noexcept = nullptr;
inline constexpr void (*raspa27_begin_move)(const char*) noexcept = nullptr;
inline constexpr void (*raspa27_end_move)() noexcept = nullptr;
inline constexpr void (*raspa27_da)(int) noexcept = nullptr;
#endif
struct Raspa27Scope {
  unsigned long long token=0;
  explicit Raspa27Scope(const char* label) noexcept { if(raspa27_enter && raspa27_leave) token=raspa27_enter(label); }
  void stop() noexcept { if(token) {raspa27_leave(token);token=0;} }
  void next(const char* label) noexcept {stop();if(raspa27_enter && raspa27_leave) token=raspa27_enter(label);}
  ~Raspa27Scope(){stop();}
};
struct Raspa27Move {
  explicit Raspa27Move(const char* label) noexcept {if(raspa27_begin_move) raspa27_begin_move(label);}
  ~Raspa27Move(){if(raspa27_end_move) raspa27_end_move();}
};
inline bool raspa27_screen(bool pass) noexcept {if(raspa27_da) raspa27_da(pass?6:5);return pass;}
