#include "term_result_batch.cuh"
#include <array>
#include <cstdio>
#include <cstring>
#include <stdexcept>
extern "C" cudaStream_t raspa_reciprocal_set_stream(cudaStream_t stream);
extern "C" cudaStream_t raspa_gpu_local_dispersion_set_stream(cudaStream_t stream);
namespace raspa_term_returns {
using Callback=void(*)(void*);
struct Sources { const double* values[4]{}; const int* counts{}; int length[4]{}; };
struct Record { double values[4][4]{}; int counts[2]{}; };
__global__ void collect(Sources sources, Record* record) {
    const unsigned i=threadIdx.x;
    if(i<16) {
        const unsigned field=i/4, word=i%4;
        if(sources.values[field] && word<static_cast<unsigned>(sources.length[field]))
            record->values[field][word]=sources.values[field][word];
    } else if(i<18 && sources.counts) record->counts[i-16]=sources.counts[i-16];
}
// One graph for a complete local water trial. Its four branches have disjoint
// buffers. A single collector depends on all four before the pinned D2H copy.
// The overlap scheduler can submit electrostatics (including its own PCG
// graphs) while this graph runs. No host callback executes inside a graph.
thread_local bool graphEnabled=false;
struct EvaluationGraph {
    static constexpr int begin[5]={0,2,5,7,10};
    PendingKernel pending[11];
    cudaGraph_t graph{};
    cudaGraphExec_t exec{};
    cudaGraphNode_t nodes[11]{};
    void* functions[11]{};
    unsigned long long builds{}, launches{}, replays{}, partial{}, rejected{};
    void clear() {
        if(exec) cudaGraphExecDestroy(exec);
        if(graph) cudaGraphDestroy(graph);
        graph=nullptr;
        exec=nullptr;
    }
    ~EvaluationGraph() { clear(); }
    cudaError_t prepare(Record* host, Record* gpu) {
        for(int i=0;i<11 && exec;++i)
            if(functions[i]!=pending[i].params.func) clear();
        if(exec) {
            // Refresh every argument, even after a buffer moved, a trial was
            // rejected, or a volume change replaced the dispersion kernel.
            for(int i=0;i<11;++i) {
                const auto rc=cudaGraphExecKernelNodeSetParams(exec,nodes[i],&pending[i].params);
                if(rc!=cudaSuccess) return rc;
            }
            return cudaSuccess;
        }
        cudaError_t rc=cudaGraphCreate(&graph,0);
        if(rc!=cudaSuccess) return rc;
        cudaGraphNode_t ends[4]{};
        for(int k=0;k<4;++k) {
            for(int i=begin[k];i<begin[k+1];++i) {
                auto prev=i==begin[k] ? nullptr : &nodes[i-1];
                rc=cudaGraphAddKernelNode(&nodes[i],graph,prev,prev?1:0,&pending[i].params);
                if(rc!=cudaSuccess) return rc;
                functions[i]=pending[i].params.func;
            }
            ends[k]=nodes[begin[k+1]-1];
        }
        functions[10]=pending[10].params.func;
        rc=cudaGraphAddKernelNode(&nodes[10],graph,ends,4,&pending[10].params);
        if(rc!=cudaSuccess) return rc;
        cudaGraphNode_t copy{};
        cudaMemcpy3DParms io{};
        io.srcPtr=make_cudaPitchedPtr(gpu,sizeof(Record),sizeof(Record),1);
        io.dstPtr=make_cudaPitchedPtr(host,sizeof(Record),sizeof(Record),1);
        io.extent=make_cudaExtent(sizeof(Record),1,1);
        io.kind=cudaMemcpyDeviceToHost;
        rc=cudaGraphAddMemcpyNode(&copy,graph,&nodes[10],1,&io);
        if(rc!=cudaSuccess) return rc;
        rc=cudaGraphInstantiate(&exec,graph,nullptr,nullptr,0);
        if(rc==cudaSuccess) ++builds;
        return rc;
    }
    cudaError_t dispatch(unsigned mask, Sources sources, Record* host, Record* gpu, cudaStream_t stream) {
        if(mask==15) {
            pending[10].set(1,32,0,collect,sources,gpu);
            const auto prev=builds;
            auto rc=prepare(host,gpu);
            if(rc==cudaSuccess) {
                rc=cudaGraphLaunch(exec,stream);
                if(rc==cudaSuccess) {
                    ++launches;
                    if(builds==prev) ++replays;
                }
                // A failed launch is never retried on a modified ledger.
                return rc;
            }
            clear();
            ++rejected;
            return rc;
        }
        // A memo hit or a rebuild can skip parts of the graph. Launch only
        // the submitted kernels in ordinary stream order without stale nodes.
        ++partial;
        for(int k=0;k<4;++k) if(mask&(1u<<k))
            for(int i=begin[k];i<begin[k+1];++i) {
                const auto& p=pending[i].params;
                const auto rc=cudaLaunchKernel(p.func,p.gridDim,p.blockDim,p.kernelParams,p.sharedMemBytes,stream);
                if(rc!=cudaSuccess) return rc;
            }
        return cudaSuccess;
    }
};
struct Frame {
    unsigned queued{};
    bool submitted{};
    cudaEvent_t pairDone{};
    Sources sources{}; double* out[4]{}; int* countOut{};
    Callback next{}; void* ctx{}; unsigned mask{}, transfers{};
    cudaError_t failure=cudaSuccess;
};
thread_local Frame* active{};
struct Buffers {
    EvaluationGraph evaluation;
    int device=-1; Record* gpu{}; Record* pinned{};
    cudaStream_t shortStream{};
    unsigned long long masks[16]{}, evaluations{}, one{}, mixed{}, empty{}, over{};
    cudaError_t prepare() {
        int now=-1; auto rc=cudaGetDevice(&now);
        if(rc!=cudaSuccess || (device>=0 && device!=now)) return cudaErrorInvalidDevice;
        device=now;
        if(!gpu && (rc=cudaMalloc(&gpu,sizeof(Record)))!=cudaSuccess)return rc;
        if(!pinned && (rc=cudaMallocHost(&pinned,sizeof(Record)))!=cudaSuccess)return rc;
        if(!shortStream && (rc=cudaStreamCreateWithFlags(&shortStream,cudaStreamNonBlocking))!=cudaSuccess)return rc;
        return cudaSuccess;
    }
    ~Buffers() {
        if(evaluation.launches || evaluation.partial || evaluation.rejected)
            std::fprintf(stderr,"MBX_WATER_EVALUATION_GRAPH builds=%llu launches=%llu replays=%llu partial=%llu errors=%llu\n",
                         evaluation.builds,evaluation.launches,evaluation.replays,evaluation.partial,evaluation.rejected);
        if(evaluations) {
            std::fprintf(stderr,"MBX_PACKED_EVALUATIONS n=%llu single=%llu single_all_four=%llu empty=%llu multiple=%llu\n",evaluations,one,mixed,empty,over);
            for(unsigned i=1;i<16;++i) if(masks[i]) std::fprintf(stderr,"MBX_PACKED_D2H mask=%u count=%llu bytes=%zu\n",i,masks[i],sizeof(Record));
        }
        // Keep shortStream handle valid across thread-local teardown order so
        // peer translation-unit destructors synchronizing lastStream stay safe.
        // (on the device that owns the stream, the graph and the record, which need not be the current one when
        // the thread ends: on another device these calls fail and leave them allocated)
        int now=-1;
        const bool switched=device>=0 && cudaGetDevice(&now)==cudaSuccess && now!=device && cudaSetDevice(device)==cudaSuccess;
        if(shortStream && cudaStreamSynchronize(shortStream)!=cudaSuccess) cudaGetLastError();
        evaluation.clear();
        if(gpu)cudaFree(gpu);
        if(pinned)cudaFreeHost(pinned);
        if(switched)cudaSetDevice(now);
        cudaGetLastError();
    }
};
thread_local Buffers buffers;
cudaStream_t shortRangeStream() noexcept {
    return active ? buffers.shortStream : nullptr;
}
bool deferPair(cudaEvent_t ready) {
    if(!active || active->pairDone || (active->mask & (1u<<Pair))) return false;
    active->pairDone=ready;
    return true;
}
PendingKernel* reserveGraphNodes(Kind k,cudaStream_t stream) {
    if(!graphEnabled || !active || !stream || stream!=buffers.shortStream ||
       active->submitted || ((active->queued|active->mask)&(1u<<k))) return nullptr;
    active->queued|=1u<<k;
    return buffers.evaluation.pending+EvaluationGraph::begin[k];
}
void cancelGraphNodes(Kind k) noexcept {
    if(active && !active->submitted) active->queued&=~(1u<<k);
}
void submit(Frame& f) {
    if(f.submitted) return;
    if(!f.mask || f.failure!=cudaSuccess)return;
    auto& b=buffers;
    cudaStream_t s=b.shortStream;
    if(f.pairDone) {
        if((f.failure=cudaStreamWaitEvent(s,f.pairDone,0))!=cudaSuccess)return;
        f.pairDone=nullptr;
    }
    if(f.queued) {
        f.failure=b.evaluation.dispatch(f.queued,f.sources,b.pinned,b.gpu,s);
        if(f.failure!=cudaSuccess) return;
        if(f.queued==15) { f.submitted=true; return; }
    }
    collect<<<1,32,0,s>>>(f.sources,b.gpu);
    if((f.failure=cudaGetLastError())!=cudaSuccess)return;
    if((f.failure=cudaMemcpyAsync(b.pinned,b.gpu,sizeof(Record),cudaMemcpyDeviceToHost,s))!=cudaSuccess)return;
    f.submitted=true;
}
void flush(Frame& f) {
    if(!f.mask || f.failure!=cudaSuccess)return;
    auto& b=buffers;
    submit(f);
    if(f.failure!=cudaSuccess)return;
    if((f.failure=cudaStreamSynchronize(b.shortStream))!=cudaSuccess)return;
    for(unsigned i=0;i<4;++i) if(f.out[i])
        std::memcpy(f.out[i],b.pinned->values[i],f.sources.length[i]*sizeof(double));
    if(f.countOut)std::memcpy(f.countOut,b.pinned->counts,2*sizeof(int));
    ++b.masks[f.mask];
    ++f.transfers;
    if(f.mask==15 && f.transfers==1) ++b.mixed;
    f.sources={};for(auto& out:f.out)out=nullptr;
    f.mask=0;f.countOut=nullptr;f.submitted=false;f.queued=0;
}
cudaError_t read(Kind k,double* host,const double* device,int n,int* countHost,const int* countDevice) {
    if(!active) {
        auto rc=cudaMemcpy(host,device,n*sizeof(double),cudaMemcpyDeviceToHost);
        if(rc==cudaSuccess && countHost) rc=cudaMemcpy(countHost,countDevice,2*sizeof(int),cudaMemcpyDeviceToHost);
        return rc;
    }
    auto& f=*active;
    const unsigned mask=1U<<k;
    if(f.mask&mask)flush(f);
    if(f.failure!=cudaSuccess)return f.failure;
    f.mask|=mask;f.sources.values[k]=device;f.sources.length[k]=n;f.out[k]=host;
    if(countHost){f.sources.counts=countDevice;f.countOut=countHost;}
    if(f.queued && f.mask==15) submit(f);
    if(f.failure!=cudaSuccess)return f.failure;
    if(f.next)f.next(f.ctx);
    flush(f);
    return f.failure;
}
}
extern "C" int raspa_water_evaluation_graph(int enable) {
    const bool previous=raspa_term_returns::graphEnabled;
    raspa_term_returns::graphEnabled=enable!=0;
    return previous?1:0;
}
extern "C" void raspa_run_packed_terms(void(*next)(void*),void* ctx) {
    using namespace raspa_term_returns;
    if(active)throw std::logic_error("Nested MBX evaluations cannot share returned component data");
    // (a failed runtime call stays the last error of the thread until it is read: left there, the next launch of
    // another unit, which checks cudaGetLastError(), reports it as its own)
    if(buffers.prepare()!=cudaSuccess){
        cudaGetLastError();
        throw std::runtime_error("Could not initialize MBX short-range CUDA stream");
    }
    Frame frame;frame.next=next;frame.ctx=ctx;
    struct StreamScope {
        cudaStream_t stream{};
        cudaStream_t prevRecip{};
        cudaStream_t prevReal{};
        Frame& f;
        explicit StreamScope(cudaStream_t s,Frame& frameRef) noexcept
            : stream(s),
              prevRecip(raspa_reciprocal_set_stream(s)),
              prevReal(raspa_gpu_local_dispersion_set_stream(s)),
              f(frameRef) {}
        ~StreamScope() {
            active=nullptr;
            raspa_reciprocal_set_stream(prevRecip);
            raspa_gpu_local_dispersion_set_stream(prevReal);
            if(f.pairDone && stream) {
                if(cudaStreamWaitEvent(stream,f.pairDone,0)!=cudaSuccess) cudaGetLastError();
                f.pairDone=nullptr;
            }
            if(stream && cudaStreamSynchronize(stream)!=cudaSuccess) cudaGetLastError();
        }
    } scope(buffers.shortStream,frame);
    active=&frame;next(ctx);flush(frame);
    if(frame.failure!=cudaSuccess){
        cudaGetLastError();
        throw std::runtime_error("Could not fetch MBX component results");
    }
    ++buffers.evaluations;
    if(frame.transfers==1)++buffers.one;
    if(frame.transfers==0)++buffers.empty;
    if(frame.transfers>1)++buffers.over;
}
extern "C" bool raspa_packed_terms_active() {return raspa_term_returns::active!=nullptr;}
extern "C" void raspa_packed_dispersion_components(void(*real)(void*),void(*rec)(void*),void* ctx) {
    using namespace raspa_term_returns;
    if(!active){real(ctx);rec(ctx);return;}
    auto& f=*active;
    struct Restore{Frame& f;Callback cb;void* ctx;~Restore(){f.next=cb;f.ctx=ctx;}} restore{f,f.next,f.ctx};
    struct Once {
        Callback call;void* ctx;
        Frame* frame;Callback outer;void* outerCtx;
        bool done=false,fromRead=false;
        static void advance(void* p){
            auto& s=*static_cast<Once*>(p);
            if(!s.done){
                s.done=true;
                s.frame->next=s.outer;
                s.frame->ctx=s.outerCtx;
                s.call(s.ctx);
                if(s.fromRead && s.frame->mask && s.outer) s.outer(s.outerCtx);
            }
        }
        static void advanceFromRead(void* p){
            auto& s=*static_cast<Once*>(p);
            s.fromRead=true;
            advance(p);
        }
    } step{rec,ctx,&f,f.next,f.ctx};
    f.next=Once::advanceFromRead;f.ctx=&step;
    real(ctx);Once::advance(&step);
}
extern "C" void raspa_packed_terms_counters(unsigned long long* values) noexcept {
    if(!values) return;
    const auto& b=raspa_term_returns::buffers;
    values[0]=b.evaluations;
    values[1]=b.one;
    values[2]=b.mixed;
    values[3]=b.empty;
    values[4]=b.over;
    values[5]=b.evaluation.builds;
    values[6]=b.evaluation.launches;
    values[7]=b.evaluation.replays;
    values[8]=b.evaluation.partial;
    values[9]=b.evaluation.rejected;
}
