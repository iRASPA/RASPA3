#pragma once
// Included inside water_full. Geometry keys refer to the complete MBX site
// arrays, including the virtual charge site, after the MBX reordering.
struct TrialStatistics {
    unsigned long long warm{}, cold{}, checks{}, skipped{}, rebuilt{}, reusedPairs{}, builtPairs{}, gathers{};
    unsigned long long partialUploads{}, siteCopies{};
    ~TrialStatistics() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if(flag && !std::strcmp(flag,"1") && siteCopies)
            std::fprintf(stderr,"MBX_WATER_RESIDENT partial_uploads=%llu site_copies=%llu\n",partialUploads,siteCopies);
        if(flag && !std::strcmp(flag,"1") && (warm||cold||checks||rebuilt||builtPairs||gathers))
            std::fprintf(stderr,"MBX_WATER_PCG5 warm=%llu cold=%llu device_checks=%llu blocks_skipped=%llu "
                         "blocks_built=%llu neighbor_pairs_reused=%llu neighbor_pairs_tested=%llu fast_pme=%llu\n",
                         warm,cold,checks,skipped,rebuilt,reusedPairs,builtPairs,gathers);
    }
};
inline thread_local TrialStatistics trialStats;

struct GeometryCache {
    Buffer<unsigned char> device;
    Buffer<unsigned> adjacency;
    std::vector<double> xyz, pol, factors;
    std::array<double,7> geometry{};
    std::vector<unsigned char> flags;
    bool valid=false, listValid=false, blocksValid=false;
    // One byte per site followed by one per water. A row of the neighbor
    // bitset is reusable only for columns with unchanged endpoints.
    void prepare(int n, const double* pos,const double* polar,const double* damp,
                 const double* lengths,double cutoff,double alpha,double acc,double gamma,
                 bool list,bool blocks) {
        const std::array<double,7> key{lengths[0],lengths[1],lengths[2],cutoff,alpha,acc,gamma};
        const bool match=valid && geometry==key && xyz.size()==3*size_t(n);
        valid=false;
        flags.assign(n+n/4,0);
        int same=0, unchanged=0;
        if(match) for(int i=0;i<n;i+=4) {
            bool keep=blocks && blocksValid;
            for(int j=i;j<i+4;++j) {
                const bool fixed=!std::memcmp(xyz.data()+3*j,pos+3*j,3*sizeof(double));
                if (list && listValid && fixed) {flags[j]=1; ++same;}
                keep=keep && fixed && pol[j]==polar[j] && factors[j]==damp[j];
            }
            if(keep) {flags[n+i/4]=1; ++unchanged;}
        }
        if (blocks) {
            trialStats.skipped+=unchanged;
            trialStats.rebuilt+=n/4-unchanged;
        }
        if (list) {
            const auto hits=static_cast<unsigned long long>(same)*(same-1);
            trialStats.reusedPairs+=hits;
            trialStats.builtPairs+=static_cast<unsigned long long>(n)*(n-1)-hits;
            adjacency.reserve(size_t(n)*((n+31)/32));
            // Avoid reading uninitialized words for a new list.
            if(!match || !listValid)
                check(cudaMemset(adjacency.p,0,size_t(n)*((n+31)/32)*sizeof(unsigned)),"init water neighbor bits");
        }
        device.upload(flags.data(),flags.size());
        xyz.assign(pos,pos+3*n);
        pol.assign(polar,polar+n);
        factors.assign(damp,damp+n);
        geometry=key;
        listValid=list;
        blocksValid=blocks;
    }
};

// The accepted-state warm start lives in warm_start.cuh (shared with CO2).
