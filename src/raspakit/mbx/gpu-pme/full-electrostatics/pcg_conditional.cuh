#pragma once
// Included in molecular_pcg. A CUDA 12.4+ conditional graph repeats the
// original iteration. Both the initial guard and tail guard are on device.
#if CUDART_VERSION >= 12040
static __global__ void setPCGContinue(cudaGraphConditionalHandle handle,const Scalars* s,long long budget) {
    cudaGraphSetConditional(handle,!s->progress.stopped && s->progress.iterations<budget);
}
#endif

struct ConditionalStatistics {
    unsigned long long captures{}, launches{}, activeSteps{}, readbacks{};
};
inline thread_local ConditionalStatistics conditionalStatistics;

struct ConditionalPCG {
    cudaStream_t stream{};
    cudaGraphExec_t exec{};
    pcg_graph::Key key{};
    long long limit=0;
    unsigned long long captures{}, launches{}, iterations{}, readbacks{};
    ConditionalPCG()=default;
    ConditionalPCG(const ConditionalPCG&)=delete;
    ConditionalPCG& operator=(const ConditionalPCG&)=delete;
    ~ConditionalPCG() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if(launches && flag && std::strcmp(flag,"1")==0)
            std::fprintf(stderr,"MBX_WATER_WHILE captures=%llu launches=%llu active_steps=%llu residual_readbacks=%llu\n",
                         captures,launches,iterations,readbacks);
        if(exec) cudaGraphExecDestroy(exec);
        if(stream) cudaStreamDestroy(stream);
    }
    template<class Operator,class Queue>
    void prepare(const pcg_graph::Key& next, Operator& reciprocal, Queue& queue,
                 const Scalars* state,long long budget) {
#if CUDART_VERSION >= 12040
        using full_electrostatics::checkCuda;
        if(exec && next==key && budget==limit) return;
        checkCuda(cudaStreamSynchronize(nullptr),"drain before conditional PCG capture");
        if(exec) {
            checkCuda(cudaGraphExecDestroy(exec),"retire conditional PCG");
            exec=nullptr;
        }
        if(!stream) checkCuda(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking),"conditional PCG stream");
        cudaGraph_t graph{};
        checkCuda(cudaGraphCreate(&graph,0),"create conditional PCG");
        bool capturing=false;
        try {
            cudaGraphConditionalHandle handle{};
            checkCuda(cudaGraphConditionalHandleCreate(&handle,graph,0,0),"PCG conditional handle");
            cudaGraphNode_t guard{},loop{};
            void* args[]={&handle,&state,&budget};
            cudaKernelNodeParams start{};
            start.func=reinterpret_cast<void*>(setPCGContinue);
            start.gridDim=dim3(1); start.blockDim=dim3(1);
            start.kernelParams=args;
            checkCuda(cudaGraphAddKernelNode(&guard,graph,nullptr,0,&start),"guard PCG loop");
            cudaGraphNodeParams spec{};
            spec.type=cudaGraphNodeTypeConditional;
            spec.conditional.handle=handle;
            spec.conditional.type=cudaGraphCondTypeWhile;
            spec.conditional.size=1;
#if CUDART_VERSION >= 13000
            // CUDA 13 takes optional per-edge data before the dependency count.
            checkCuda(cudaGraphAddNode(&loop,graph,&guard,nullptr,1,&spec),"add PCG while node");
#else
            checkCuda(cudaGraphAddNode(&loop,graph,&guard,1,&spec),"add PCG while node");
#endif
            auto body=spec.conditional.phGraph_out[0];
            reciprocal.setPlanStream(stream);
            checkCuda(cudaStreamBeginCaptureToGraph(stream,body,nullptr,nullptr,0,cudaStreamCaptureModeThreadLocal),
                      "begin conditional PCG capture");
            capturing=true;
            queue(stream);
            setPCGContinue<<<1,1,0,stream>>>(handle,state,budget);
            cudaGraph_t captured{};
            auto end=cudaStreamEndCapture(stream,&captured);
            capturing=false;
            checkCuda(end,"end conditional PCG capture");
            if(captured!=body) throw std::runtime_error("conditional PCG graph body mismatch");
            reciprocal.setPlanStream(nullptr);
            checkCuda(cudaGraphInstantiate(&exec,graph,nullptr,nullptr,0),"instantiate conditional PCG");
        } catch (...) {
            if(capturing) {
                cudaGraph_t unused{};
                cudaStreamEndCapture(stream,&unused);
            }
            cudaGraphDestroy(graph);
            reciprocal.setPlanStream(nullptr);
            // Do not leave the capture or cleanup status for the next launch check of this thread.
            cudaGetLastError();
            throw;
        }
        cudaGraphDestroy(graph);
        key=next;limit=budget;
        ++captures; ++conditionalStatistics.captures;
#else
        throw std::runtime_error("Conditional PCG requires a CUDA 12.4 or newer build");
#endif
    }
    void launch() {
        full_electrostatics::checkCuda(cudaGraphLaunch(exec,nullptr),"launch conditional PCG");
        ++launches; ++conditionalStatistics.launches;
    }
    // The caller enqueues a fresh b-Ax norm in pap after the graph on the
    // same stream. Read it together with the final recurrence status.
    Scalars readVerified(const Scalars* s) {
        Scalars result{};
        full_electrostatics::checkCuda(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost),
                                       "read conditional PCG progress and true residual");
        ++readbacks; ++conditionalStatistics.readbacks;
        iterations+=result.progress.iterations;
        conditionalStatistics.activeSteps+=result.progress.iterations;
        return result;
    }
};
