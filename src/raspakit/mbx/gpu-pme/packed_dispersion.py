"""Scheduling only. Accept exactly the MBX 1.4 dispersion overlay before and after conversion."""
from pathlib import Path
import hashlib
def packed_source(original):
    first=original.index("    bool eligible=energy_only && mc_local_dispersion::mode")
    tc=original.index("    mc_local_dispersion::Clock::time_point t1;",first)
    rr=original.index("    if (ewald_alpha_ > 0 && use_pbc_ && !use_ghost)",tc)
    end=original.index("    if(profile) mc_local_dispersion::metrics.reciprocal_self",rr)
    end=original.index("\n",end)+1
    real=original[first:tc]
    recip=original[rr:original.index("    if(profile) mc_local_dispersion::metrics.reciprocal_self",rr)]
    assert "disp_energy_=mc_local_dispersion::cache.evaluate" in real
    assert recip.count("disp_energy_ += rec_energy + self_energy;")==1
    pre='''#if defined(__ELF__)
extern "C" bool raspa_packed_terms_active() __attribute__((weak));
extern "C" void raspa_packed_dispersion_components(void(*)(void*),void(*)(void*),void*) __attribute__((weak));
#else
static constexpr auto raspa_packed_terms_active=static_cast<bool(*)()>(nullptr);
static constexpr auto raspa_packed_dispersion_components=static_cast<void(*)(void(*)(void*),void(*)(void*),void*)>(nullptr);
#endif
'''
    block='''    const bool overlap_returns = energy_only && raspa_packed_terms_active &&
                                   raspa_packed_dispersion_components && raspa_packed_terms_active();
    double reciprocalAndSelf=0.0;
    double reciprocalSeconds=0.0;
    const auto realComponent=[&]() {
'''+real+'''    };
    const auto reciprocalComponent=[&]() {
    const auto begin=profile ? mc_local_dispersion::Clock::now() : mc_local_dispersion::Clock::time_point{};
'''+recip.replace('disp_energy_ += rec_energy + self_energy;', 'reciprocalAndSelf = rec_energy + self_energy;')+'''    if (profile) reciprocalSeconds+=std::chrono::duration<double>(mc_local_dispersion::Clock::now()-begin).count();
    };
    if(overlap_returns) {
      struct Calls {decltype(realComponent)& real;decltype(reciprocalComponent)& reciprocal;} calls{realComponent,reciprocalComponent};
      raspa_packed_dispersion_components([](void* p){static_cast<Calls*>(p)->real();},
                                         [](void* p){static_cast<Calls*>(p)->reciprocal();}, &calls);
    } else {
      realComponent();reciprocalComponent();
    }
    if (ewald_alpha_ > 0 && use_pbc_ && !use_ghost) disp_energy_+=reciprocalAndSelf;
    if(profile) {
        ++mc_local_dispersion::metrics.timed;
        mc_local_dispersion::metrics.reciprocal_self+=reciprocalSeconds;
        mc_local_dispersion::metrics.real+=std::chrono::duration<double>(mc_local_dispersion::Clock::now()-t0).count()-reciprocalSeconds;
    }
'''
    return (original[:first]+block+original[end:]).replace('#include "local_real_dispersion.inc"','#include "local_real_dispersion.inc"\n'+pre,1)
