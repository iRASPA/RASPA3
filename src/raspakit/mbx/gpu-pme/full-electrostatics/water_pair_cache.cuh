// Real-space Thole/Ewald tensor coefficients, indexed by the ordered pair of MBX charge sites.
#pragma once
#include "device_workspace.cuh"
#include <array>

namespace water_full {
struct PairCache {
    full_electrostatics::Buffer<double2> coefficients;
    full_electrostatics::Buffer<unsigned char> reuse;
    std::vector<unsigned char> same;
    std::vector<double> xyz, factors;
    std::array<double,5> geometry{};
    bool valid = false;
    unsigned long long calls{}, eligible{}, rebuilds{};

    bool prepare(int n, const double* positions, const double* damp, const double* lengths,
                 double cutoff, double alpha) {
        const std::array<double,5> next{lengths[0],lengths[1],lengths[2],cutoff,alpha};
        const bool matched = valid && xyz.size()==3*size_t(n) && geometry==next;
        // Each later pair write changes the memo. A transfer, launch or SCF failure must invalidate it.
        valid=false;
        if (!coefficients.tryReservePairs(n)) return false;
        same.assign(n,0);
        std::size_t count=0;
        if (matched) {
            for(int i=0;i<n;++i) {
                same[i] = std::memcmp(xyz.data()+3*i,positions+3*i,3*sizeof(double))==0 &&
                          std::memcmp(factors.data()+i,damp+i,sizeof(double))==0;
                count += same[i];
            }
        }
        reuse.upload(same.data(),n);
        xyz.assign(positions,positions+3*n);
        factors.assign(damp,damp+n);
        geometry=next;
        ++calls;
        if(!matched) ++rebuilds;
        eligible+=count ? count*(count-1) : 0; // before applying the intermolecular cutoff
        return true;
    }
    ~PairCache() {
        const char* setting=std::getenv("RASPA_MBX_CACHE_STATS");
        if (calls && setting && std::strcmp(setting,"1")==0)
            std::fprintf(stderr,"MBX_GPU_WATER_PAIR_TENSORS calls=%llu full_keys=%llu unchanged_ordered_pairs_before_cutoff=%llu\n",
                         calls,rebuilds,eligible);
    }
};
} // namespace water_full
