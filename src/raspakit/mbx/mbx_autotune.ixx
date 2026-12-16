module;

export module mbx_autotune;

import std;

import system;

/// The timing pilot of 'MBXAutoTune': measures the candidate settings on copies of the system before the run, and
/// applies the fastest. It is not called from the sampling loop.
export namespace MBXTuning
{
void tune(System& system, std::size_t seed, bool singleSystem, std::size_t printEvery = 10uz,
          std::size_t productionCycles = 0uz);
}
