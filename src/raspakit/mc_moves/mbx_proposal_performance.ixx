export module mbx_proposal_performance;

import std;
import mc_moves_move_types;

export struct MBXProposalMeter
{
  struct Stage
  {
    std::size_t entered{}, drawn{}, passed{}, corrected{}, accepted{};
    double seconds{};
  };
  const void* system{};
  std::array<Stage, std::to_underlying(Move::Types::Count)> byMove{};
  std::array<Stage, 4> swapBranches{};  // conventional insert/delete, CBMC insert/delete
  std::size_t outerTrials{}, outerAccepted{};
};

export inline thread_local std::span<MBXProposalMeter> mbxActiveProposalMeters{};

export inline MBXProposalMeter* mbxProposalMeterFor(const void* system)
{
  for (auto& meter : mbxActiveProposalMeters)
    if (meter.system == system) return &meter;
  return nullptr;
}

export class MBXStageOneScope
{
  MBXProposalMeter::Stage* stage{};
  MBXProposalMeter::Stage* branch{};
  MBXProposalMeter::Stage* correction{};
  std::chrono::steady_clock::time_point start{};
  void finish() noexcept
  {
    if (!stage) return;
    const double duration = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    stage->seconds += duration;
    if (branch) branch->seconds += duration;
    stage = nullptr;
  }

 public:
  template <class Enabled>
  MBXStageOneScope(const void* system, Move::Types move, Enabled enabled, int swapBranch = -1)
  {
    if (auto* meter = mbxProposalMeterFor(system); meter && enabled())
    {
      stage = &meter->byMove[std::to_underlying(move)];
      ++stage->entered;
      if (swapBranch >= 0)
      {
        branch = &meter->swapBranches.at(swapBranch);
        ++branch->entered;
      }
      start = std::chrono::steady_clock::now();
    }
  }
  MBXStageOneScope(const MBXStageOneScope&) = delete;
  bool decision(bool passed) noexcept
  {
    if (stage)
    {
      ++stage->drawn;
      stage->passed += passed;
      if (branch)
      {
        ++branch->drawn;
        branch->passed += passed;
      }
      if (passed) correction = stage;
      finish();
    }
    return passed;
  }
  bool secondDecision(bool accepted) noexcept
  {
    if (correction)
    {
      ++correction->corrected;
      correction->accepted += accepted;
      if (branch)
      {
        ++branch->corrected;
        branch->accepted += accepted;
      }
      correction = nullptr;
    }
    return accepted;
  }
  ~MBXStageOneScope() { finish(); }
};
