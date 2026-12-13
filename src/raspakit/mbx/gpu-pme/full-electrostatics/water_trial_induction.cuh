#pragma once
// Included inside water_full. Geometry keys refer to the complete MBX site
// arrays, including the virtual charge site, after the MBX reordering.
struct TrialStatistics {
    unsigned long long warm{}, cold{}, checks{}, skipped{}, rebuilt{}, reusedPairs{}, builtPairs{}, gathers{};
    ~TrialStatistics() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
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

// A two-entry cache is keyed by exact retained atom coordinates. Promotion
// requires a match against the MC state, never the last evaluated proposal.
// In the symmetric variables keep u* - u_geometry. On a hit use the new
// geometry and add only this correction before building the initial residual.
__global__ void predict(int dims,double* u,const double* correction,double* guess) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<dims) {
        guess[i]=u[i];
        if(correction) u[i]+=correction[i];
    }
}
__global__ void saveCorrection(int dims,const double* u,const double* guess,double* correction) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<dims) correction[i]=u[i]-guess[i];
}
struct WarmEntry {
    Buffer<double> correction;
    std::vector<double> xyz, polar, damping;
    std::array<double,7> cell{};
    std::array<int,3> grid{};
    const void* owner{};
    bool valid{};
};
struct WarmCache {
    WarmEntry entries[2];
    Buffer<double> guess;
    int pending=0;
    void begin(const WaterSolveRequest& request,int n,const double* pol,const double* factors,
               const double* lengths,const int* mesh,double cutoff,double alpha,double acc,double gamma,double* u) {
        const int dims=3*n;
        const std::array<double,7> key{lengths[0],lengths[1],lengths[2],cutoff,alpha,acc,gamma};
        const std::array<int,3> grid{mesh[0],mesh[1],mesh[2]};
        int found=-1;
        for (int k=0;k<2 && request.accepted;++k) {
            const auto& e=entries[k];
            if (e.valid && e.owner==request.owner && e.cell==key && e.grid==grid &&
                e.xyz.size()==request.count && e.polar.size()==size_t(n) &&
                !std::memcmp(request.accepted,e.xyz.data(),request.count*sizeof(double)) &&
                !std::memcmp(pol,e.polar.data(),n*sizeof(double)) &&
                !std::memcmp(factors,e.damping.data(),n*sizeof(double))) {found=k;break;}
        }
        pending=found>=0 ? 1-found : 1-pending;
        auto& target=entries[pending];
        target.valid=false;
        target.correction.reserve(dims);
        guess.reserve(dims);
        target.owner=request.owner;
        target.cell=key;
        target.grid=grid;
        target.xyz.assign(request.next,request.next+request.count);
        target.polar.assign(pol,pol+n);
        target.damping.assign(factors,factors+n);
        if(found>=0) ++trialStats.warm; else ++trialStats.cold;
        predict<<<(dims+127)/128,128>>>(dims,u,found>=0 ? entries[found].correction.p : nullptr,guess.p);
    }
    void save(int dims,const double* u) {
        saveCorrection<<<(dims+127)/128,128>>>(dims,u,guess.p,entries[pending].correction.p);
    }
};
