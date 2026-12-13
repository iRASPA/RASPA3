#include "term_result_batch.cuh"
#include <array>
#include <cstdio>
#include <cstring>
#include <stdexcept>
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
struct Frame {
    cudaEvent_t pairDone{};
    Sources sources{}; double* out[4]{}; int* countOut{};
    Callback next{}; void* ctx{}; unsigned mask{}, transfers{};
    cudaError_t failure=cudaSuccess;
};
thread_local Frame* active{};
struct Buffers {
    int device=-1; Record* gpu{}; Record* pinned{};
    unsigned long long masks[16]{}, evaluations{}, one{}, mixed{}, empty{}, over{};
    cudaError_t prepare() {
        int now=-1; auto rc=cudaGetDevice(&now);
        if(rc!=cudaSuccess || (device>=0 && device!=now)) return cudaErrorInvalidDevice;
        device=now;
        if(!gpu && (rc=cudaMalloc(&gpu,sizeof(Record)))!=cudaSuccess)return rc;
        if(!pinned && (rc=cudaMallocHost(&pinned,sizeof(Record)))!=cudaSuccess)return rc;
        return cudaSuccess;
    }
    ~Buffers() {
        if(evaluations) {
            std::fprintf(stderr,"MBX_PACKED_EVALUATIONS n=%llu single=%llu single_all_four=%llu empty=%llu multiple=%llu\n",evaluations,one,mixed,empty,over);
            for(unsigned i=1;i<16;++i) if(masks[i]) std::fprintf(stderr,"MBX_PACKED_D2H mask=%u count=%llu bytes=%zu\n",i,masks[i],sizeof(Record));
        }
        if(gpu)cudaFree(gpu);
        if(pinned)cudaFreeHost(pinned);
    }
};
thread_local Buffers buffers;
bool deferPair(cudaEvent_t ready) {
    if(!active || active->pairDone || (active->mask & (1u<<Pair))) return false;
    active->pairDone=ready;
    return true;
}
void flush(Frame& f) {
    if(!f.mask || f.failure!=cudaSuccess)return;
    auto& b=buffers;
    if((f.failure=b.prepare())!=cudaSuccess)return;
    if(f.pairDone) {
        if((f.failure=cudaStreamWaitEvent(nullptr,f.pairDone,0))!=cudaSuccess)return;
        f.pairDone=nullptr;
    }
    collect<<<1,32>>>(f.sources,b.gpu);
    if((f.failure=cudaGetLastError())!=cudaSuccess)return;
    if((f.failure=cudaMemcpy(b.pinned,b.gpu,sizeof(Record),cudaMemcpyDeviceToHost))!=cudaSuccess)return;
    for(unsigned i=0;i<4;++i) if(f.out[i])
        std::memcpy(f.out[i],b.pinned->values[i],f.sources.length[i]*sizeof(double));
    if(f.countOut)std::memcpy(f.countOut,b.pinned->counts,2*sizeof(int));
    ++b.masks[f.mask];
    ++f.transfers;
    if(f.mask==15 && f.transfers==1) ++b.mixed;
    f.sources={};for(auto& out:f.out)out=nullptr;
    f.mask=0;f.countOut=nullptr;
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
    if(f.next)f.next(f.ctx);
    flush(f);
    return f.failure;
}
}
extern "C" void raspa_run_packed_terms(void(*next)(void*),void* ctx) {
    using namespace raspa_term_returns;
    if(active)throw std::logic_error("Nested MBX evaluations cannot share returned component data");
    Frame frame;frame.next=next;frame.ctx=ctx;
    struct Reset {~Reset(){active=nullptr;}} reset;
    active=&frame;next(ctx);flush(frame);
    if(frame.failure!=cudaSuccess)throw std::runtime_error("Could not fetch MBX component results");
    ++buffers.evaluations;
    if(frame.transfers==1)++buffers.one;
    if(frame.transfers==0)++buffers.empty;
    if(frame.transfers>1)++buffers.over;
}
extern "C" bool raspa_packed_terms_active() {return raspa_term_returns::active!=nullptr;}
extern "C" void raspa_packed_dispersion_components(void(*real)(void*),void(*rec)(void*),void* ctx) {
    using namespace raspa_term_returns;
    struct Once {
        Callback call;void* ctx;bool done=false;
        static void advance(void* p){auto& s=*static_cast<Once*>(p);if(!s.done){s.done=true;s.call(s.ctx);}}
    } step{rec,ctx};
    if(!active){real(ctx);rec(ctx);return;}
    auto& f=*active;
    struct Restore{Frame& f;Callback cb;void* ctx;~Restore(){f.next=cb;f.ctx=ctx;}} restore{f,f.next,f.ctx};
    f.next=Once::advance;f.ctx=&step;
    real(ctx);Once::advance(&step);
}
