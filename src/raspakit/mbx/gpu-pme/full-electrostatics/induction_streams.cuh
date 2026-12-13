// stream fork/join for a single SCF matrix-vector product. cuFFT remains on its original stream.
#pragma once
#include "device_workspace.cuh"
#include "../induction_stream_overlap.h"
#include <array>
#include <algorithm>

namespace induction_streams {
using full_electrostatics::checkCuda;
inline bool selected(const char* name) {
    const char* v=std::getenv(name);
    return v && std::strcmp(v,"1")==0;
}
class Workspace {
    cudaStream_t real_{};
    cudaEvent_t scaled_{}, realDone_{};
    cudaEvent_t time_[6]{};
    std::array<double,5> elapsed_{};
    unsigned long long serial_{}, concurrent_{}, sampled_{};
    const bool profile_=selected("MBX_PROFILE_INDUCTION_STREAMS");
    const char* species_;
    void stamp(int i, cudaStream_t stream=nullptr) {
        if(profile_) checkCuda(cudaEventRecord(time_[i],stream),"mark induction field interval");
    }
    double ms(int begin,int end) {
        float x;
        checkCuda(cudaEventElapsedTime(&x,time_[begin],time_[end]),"measure induction field interval");
        return x;
    }
public:
    full_electrostatics::Buffer<double3> parts;
    explicit Workspace(const char* species):species_(species){}
    ~Workspace() {
        if(serial_+concurrent_ && (profile_||selected("RASPA_MBX_CACHE_STATS")))
            std::fprintf(stderr,"MBX_INDUCTION_STREAMS species=%s serial_matvecs=%llu overlap_matvecs=%llu "
                         "timed_matvecs=%llu real_ms=%.9f reciprocal_ms=%.9f combine_ms=%.9f span_ms=%.9f "
                         "intersection_ms=%.9f\n",species_,serial_,concurrent_,sampled_,elapsed_[0],elapsed_[1],
                         elapsed_[2],elapsed_[3],elapsed_[4]);
        if(real_){
            // Normal calls synchronize at the SCF result; also drain outstanding work on exception paths.
            cudaStreamSynchronize(real_);
            cudaStreamDestroy(real_);
        }
        if(scaled_)cudaEventDestroy(scaled_);
        if(realDone_)cudaEventDestroy(realDone_);
        for(auto e:time_) if(e)cudaEventDestroy(e);
    }
    Workspace(const Workspace&)=delete;
    Workspace& operator=(const Workspace&)=delete;
    bool detailedProfiling() const { return profile_; }
    void countGraphReplay(bool split) {
        if(split){++concurrent_;++mbx_gpu::inductionStreamOverlapCalls;}
        else ++serial_;
    }
    void prepare(int n,bool split) {
        if(split){
            parts.reserve(n);
            if(!real_)checkCuda(cudaStreamCreateWithFlags(&real_,cudaStreamNonBlocking),"create real induction stream");
            if(!scaled_)checkCuda(cudaEventCreateWithFlags(&scaled_,cudaEventDisableTiming),"create induction fork");
            if(!realDone_)checkCuda(cudaEventCreateWithFlags(&realDone_,cudaEventDisableTiming),"create induction join");
        }
        if(profile_) for(auto& e:time_) if(!e)checkCuda(cudaEventCreate(&e),"create induction timing event");
    }
    // The scaled input, real-space tensor rows, and PME splines are produced on the default stream.
    // The child only reads them and writes parts. Only the joining kernel reads parts and recip.
    template<class Reciprocal,class Real,class Combine,class Fused>
    void apply(bool split,Reciprocal reciprocal,Real real,Combine combine,Fused fused,cudaStream_t capture=nullptr,bool firstPME=false) {
        if(capture) {
            // One DAG fork after scaling and one join before combining; the existing
            // nonblocking real stream and events were initialized by the first matvec.
            if(!split){reciprocal();fused();return;}
            checkCuda(cudaEventRecord(scaled_,capture),"capture induction fork");
            checkCuda(cudaStreamWaitEvent(real_,scaled_,0),"capture real dependency");
            if(firstPME) reciprocal();
            real(real_);
            checkCuda(cudaEventRecord(realDone_,real_),"capture real completion");
            if(!firstPME) reciprocal();
            checkCuda(cudaStreamWaitEvent(capture,realDone_,0),"capture induction join");
            combine(); return;
        }
        if(!split && !profile_){++serial_;reciprocal();fused();return;}
        stamp(0);
        if(split){
            ++concurrent_;
            checkCuda(cudaEventRecord(scaled_,nullptr),"record scaled SCF vector");
            checkCuda(cudaStreamWaitEvent(real_,scaled_,0),"wait for scaled SCF vector");
            try {
                if(firstPME){stamp(3);reciprocal();stamp(4);}
                stamp(1,real_);real(real_);stamp(2,real_);
                checkCuda(cudaEventRecord(realDone_,real_),"record real induction field");
                if(!firstPME){stamp(3);reciprocal();stamp(4);}
                checkCuda(cudaStreamWaitEvent(nullptr,realDone_,0),"join induction field branches");
                // The first mark on the critical path cannot be used as the start of combine:
                // reciprocal or real may complete last. Subtract the later endpoint below.
                combine();
                ++mbx_gpu::inductionStreamOverlapCalls;
            } catch (...) {
                // An exception before the join must release workspace buffers only after their last read.
                cudaStreamSynchronize(real_);
                throw;
            }
        } else {
            ++serial_;
            stamp(3);reciprocal();stamp(4);stamp(1);fused();stamp(2);
        }
        if(profile_){
            stamp(5);
            checkCuda(cudaEventSynchronize(time_[5]),"read induction timing intervals");
            const double realStart=ms(0,1),realEnd=ms(0,2),recStart=ms(0,3),recEnd=ms(0,4),end=ms(0,5);
            elapsed_[0]+=ms(1,2);elapsed_[1]+=ms(3,4);
            elapsed_[2]+=split?std::max(0.,end-std::max(realEnd,recEnd)):0.;
            elapsed_[3]+=end;
            elapsed_[4]+=std::max(0.,std::min(realEnd,recEnd)-std::max(realStart,recStart));
            ++sampled_;
        }
    }
};
}  // namespace induction_streams
