#pragma once

#include "induction_stream_overlap.h"
#include "molecular_pcg.h"

// ELF accepts runtime weak imports. Elsewhere, reference only pairs of symbols found
// in the installed companion at configure time. The built-in device backend has neither.
#if !defined(RASPA_MBX_DEVICE_ELECTROSTATICS) && (defined(__ELF__) || defined(RASPA_MBX_HAS_INDUCTION_STREAM_OVERLAP))
static constexpr auto setOverlap = &mbx_gpu_pme_set_induction_stream_overlap;
static constexpr auto overlapCalls = &mbx_gpu_pme_induction_stream_overlap_calls;
#else
static constexpr auto setOverlap = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto overlapCalls = static_cast<unsigned long long (*)() noexcept>(nullptr);
#endif

#if !defined(RASPA_MBX_DEVICE_ELECTROSTATICS) && (defined(__ELF__) || defined(RASPA_MBX_HAS_INDUCTION_GEOMETRY_GUESS))
static constexpr auto setGuess = &mbx_gpu_pme_set_induction_geometry_guess;
static constexpr auto guessCalls = &mbx_gpu_pme_induction_geometry_guess_calls;
#else
static constexpr auto setGuess = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto guessCalls = static_cast<unsigned long long (*)() noexcept>(nullptr);
#endif
