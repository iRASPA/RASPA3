#pragma once
#include "device_workspace.cuh"
#include <array>
#include <algorithm>

namespace pcg_graph {
inline thread_local int graphOverride=-1, pollOverride=-1, reuseOverride=-1;
inline bool reuseRequested() {
    if (reuseOverride>=0) return reuseOverride!=0;
    const char* env=std::getenv("RASPA_MBX_PCG_GRAPH_REUSE");
    return env && std::strcmp(env,"1")==0;
}
inline bool requested() {
    if (graphOverride>=0) return graphOverride!=0;
    const char* v=std::getenv("RASPA_MBX_PCG_GRAPH");
    return v && std::strcmp(v,"1")==0;
}
inline int pollInterval() {
    if (pollOverride>=0) return pollOverride;
    const char* v=std::getenv("RASPA_MBX_PCG_POLL_INTERVAL");
    if (!v || !*v || std::strcmp(v,"0")==0) return 0;
    if (std::strcmp(v,"1")==0) return 1;
    if (std::strcmp(v,"2")==0) return 2;
    throw std::invalid_argument("PCG poll interval must be 0, 1 or 2");
}

// One cache per device and species. Grid constants and cuFFT plan/axes lifetimes are
// covered by the reciprocal operator's generation; the remaining graph arguments are
// either these scalars, these device addresses, or values derived from n.
struct Key {
    int n;
    bool split;
    double self, tolerance;
    unsigned long long reciprocalGeneration;
    // Neighbor PCG captures three extra device addresses. Default entries
    // are null when using the molecular block preconditioner alone.
    std::array<const void*,19> buffers;
    bool firstPME{};
    bool operator==(const Key& other) const {
        return firstPME==other.firstPME && n==other.n && split==other.split && self==other.self && tolerance==other.tolerance &&
               reciprocalGeneration==other.reciprocalGeneration && buffers==other.buffers;
    }
};

struct Statistics {
    unsigned long long captures{}, serialReplays{}, overlapReplays{}, fallbacks{}, polls{};
};
inline thread_local Statistics statistics;

class Iteration {
    cudaStream_t stream_{};
    cudaGraphExec_t exec_{};
    Key key_{};
    bool haveKey_{};
    unsigned long long captures_{}, fallbackAttempts_{}, serial_{}, overlap_{}, maxNodes_{}, polls_{};
    const char* species_;
    void fallback(cudaError_t error) {
        ++fallbackAttempts_;
        ++statistics.fallbacks;
        if(fallbackAttempts_==1)
            std::fprintf(stderr,"MBX_PCG_GRAPH_FALLBACK species=%s reason=%s\n",species_,cudaGetErrorString(error));
        cudaGetLastError();
    }
public:
    explicit Iteration(const char* species):species_(species){}
    Iteration(const Iteration&)=delete;
    Iteration& operator=(const Iteration&)=delete;
    ~Iteration() {
        const char* stats=std::getenv("RASPA_MBX_CACHE_STATS");
        if((polls_ || captures_ || fallbackAttempts_) && stats && std::strcmp(stats,"1")==0)
            std::fprintf(stderr,"MBX_PCG_GRAPH species=%s captures=%llu serial_replays=%llu overlap_replays=%llu "
                         "capture_fallbacks=%llu max_nodes=%llu host_polls=%llu\n",species_,captures_,
                         serial_,overlap_,fallbackAttempts_,maxNodes_,polls_);
        if(exec_) cudaGraphExecDestroy(exec_);
        if(stream_) cudaStreamDestroy(stream_);
    }
    void poll() {++polls_; ++statistics.polls;}
    template<class Operator, class Queue>
    bool prepare(const Key& key, Operator& reciprocal, Queue queue) {
        if(haveKey_ && key==key_) return exec_!=nullptr;
        if(exec_){full_electrostatics::checkCuda(cudaGraphExecDestroy(exec_),"release PCG graph");exec_=nullptr;}
        haveKey_=false;
        if(!stream_){
            const auto status=cudaStreamCreateWithFlags(&stream_,cudaStreamNonBlocking);
            if(status!=cudaSuccess){fallback(status);return false;}
        }
        // Finish any earlier use of the same cuFFT plans before changing their stream
        // binding. This is only needed when capturing/rebuilding, never on a cache hit.
        full_electrostatics::checkCuda(cudaStreamSynchronize(nullptr),"prepare plans for PCG capture");
        cudaGraph_t graph{};
        cudaError_t status=cudaSuccess;
        // The plan and buffers have already executed an uncaptured full matvec. Capture
        // only on our private nonblocking stream; graph launches execute on the original
        // default stream, ordered with the solver's residual and convergence reads.
        try {
            reciprocal.setPlanStream(stream_);
            status=cudaStreamBeginCapture(stream_,cudaStreamCaptureModeThreadLocal);
            if(status==cudaSuccess) {
                key_=key;
                haveKey_=true;
                try {queue(stream_);}
                catch (...) {
                    const auto ended=cudaStreamEndCapture(stream_,&graph);
                    if(graph){cudaGraphDestroy(graph);graph=nullptr;}
                    if(ended==cudaSuccess || ended==cudaErrorStreamCaptureInvalidated ||
                       ended==cudaErrorStreamCaptureUnjoined) {
                        cudaGetLastError();
                        status=cudaErrorStreamCaptureUnsupported;
                    }
                    else {full_electrostatics::checkCuda(ended,"unwind PCG capture");}
                }
                if(status==cudaSuccess)status=cudaStreamEndCapture(stream_,&graph);
            }
        } catch (...) {
            reciprocal.setPlanStream(nullptr);
            throw;
        }
        reciprocal.setPlanStream(nullptr);
        if(status!=cudaSuccess || !graph){
            if(graph)cudaGraphDestroy(graph);
            fallback(status==cudaSuccess ? cudaErrorStreamCaptureUnsupported : status);
            return false;
        }
        size_t nodes=0;
        status=cudaGraphGetNodes(graph,nullptr,&nodes);
        if(status==cudaSuccess)
            status=cudaGraphInstantiate(&exec_,graph,nullptr,nullptr,0);
        cudaGraphDestroy(graph);
        if(status!=cudaSuccess){exec_=nullptr;fallback(status);return false;}
        ++captures_; ++statistics.captures; maxNodes_=std::max(maxNodes_,static_cast<unsigned long long>(nodes));
        return true;
    }
    void launch(bool split) {
        // A failed launch or a later asynchronous fault must propagate. Never replay a
        // potentially partially executed PCG update on top of its modified iterate.
        full_electrostatics::checkCuda(cudaGraphLaunch(exec_,nullptr),"launch PCG iteration graph");
        if(split){++overlap_; ++statistics.overlapReplays;} else {++serial_; ++statistics.serialReplays;}
    }
};
}
