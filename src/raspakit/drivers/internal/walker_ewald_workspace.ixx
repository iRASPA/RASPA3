module;

export module walker_ewald_workspace;

import std;
import system;
import ewald_structure_factor;

/// Only lend scratch between complete walker tasks. Chained MC moves can read their own trial
/// sums, and committing a move swaps the trial and accepted buffers. The latter, the framework
/// sums and electric fields are never borrowed as scratch.
export class WalkerEwaldWorkspace
{
  std::vector<std::complex<double>> x, y, z, xy;
  EwaldStructureFactor trial;

 public:
  // Exchanges and window changes can rebuild phases outside a worker scope.
  // Empty these scratch arrays at a cycle boundary before writing a checkpoint.
  static void clearTrialBuffers(System& walker)
  {
    walker.eik_x.clear();
    walker.eik_y.clear();
    walker.eik_z.clear();
    walker.eik_xy.clear();
    walker.trialEik.clear();
  }

  // One pool per stage. Compare the actual coefficients, including the
  // cutoff-dependent length. Different host charges or dipoles cannot alias
  // a different result. No pool lookups occur during Monte Carlo moves.
  class FrameworkPool
  {
    std::mutex mutex;
    std::vector<EwaldStructureFactor> entries;

   public:
    void share(EwaldStructureFactor& fixed)
    {
      if (fixed.empty() || fixed.hasGroupSums) return;
      std::scoped_lock lock(mutex);
      for (const auto& entry : entries)
      {
        if (&fixed.values() == &entry.values()) return;
        if (fixed.values() == entry.values())
        {
          fixed = entry;
          return;
        }
      }
      fixed.freezeFramework();
      entries.push_back(fixed);
    }
  };

  class Scope
  {
    WalkerEwaldWorkspace& worker;
    System& system;

    // A freshly initialized or restored system may already own the larger allocation.
    static void lend(auto& buffer, auto& destination) noexcept
    {
      if (buffer.capacity() > destination.capacity()) destination = std::move(buffer);
    }

   public:
    Scope(WalkerEwaldWorkspace& scratch, System& walker) noexcept : worker(scratch), system(walker)
    {
      lend(worker.x, system.eik_x);
      lend(worker.y, system.eik_y);
      lend(worker.z, system.eik_z);
      lend(worker.xy, system.eik_xy);
      lend(worker.trial.sum, system.trialEik.sum);
      lend(worker.trial.groupSums, system.trialEik.groupSums);
      // Discard the unused suffix when switching meshes. Retain the allocation.
      if (system.trialEik.size() > system.storedEik.size()) system.trialEik.sum.resize(system.storedEik.size());
      system.trialEik.hasGroupSums = false;
    }

    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;

    ~Scope()
    {
      worker.x = std::move(system.eik_x);
      worker.y = std::move(system.eik_y);
      worker.z = std::move(system.eik_z);
      worker.xy = std::move(system.eik_xy);
      worker.trial = std::exchange(system.trialEik, {});
    }
  };
};
