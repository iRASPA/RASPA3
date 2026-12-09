// Run on a CUDA device. A partially recorded iteration must not change its input.
#include "pcg_iteration_graph.cuh"
#include <cstdio>
#include <stdexcept>
__global__ void increment(int* value) { (*value)++; }
struct Plan {
    cudaStream_t selected{};
    void setPlanStream(cudaStream_t s) {selected=s;}
};
int main() {
    using full_electrostatics::checkCuda;
    int* counter=nullptr;
    checkCuda(cudaMalloc(&counter,sizeof(int)),"allocate test counter");
    checkCuda(cudaMemset(counter,0,sizeof(int)),"clear test counter");
    {
        Plan plan;
        pcg_graph::Iteration graph{"injected-capture-failure"};
        pcg_graph::Key key{1,false,1.,1e-9,1,{}};
        key.buffers[0]=counter;
        unsigned captures=0;
        auto bad=[&](cudaStream_t stream){
            ++captures;increment<<<1,1,0,stream>>>(counter);
            throw std::runtime_error("injected after the first captured kernel");
        };
        if(graph.prepare(key,plan,bad)||graph.prepare(key,plan,bad)||captures!=1||plan.selected)
            throw std::runtime_error("failed graph capture was reused or left a plan bound");
        int value=-1;checkCuda(cudaMemcpy(&value,counter,sizeof(value),cudaMemcpyDeviceToHost),"read untouched counter");
        if(value!=0)throw std::runtime_error("incomplete capture executed a node");
        increment<<<1,1>>>(counter); // uncaptured fallback
        auto good=[&](cudaStream_t stream){++captures;increment<<<1,1,0,stream>>>(counter);};
        ++key.reciprocalGeneration;
        if(!graph.prepare(key,plan,good)||!graph.prepare(key,plan,good)||captures!=2||plan.selected)
            throw std::runtime_error("valid new key failed to capture or was unnecessarily recaptured");
        graph.launch(false);graph.launch(false);
        checkCuda(cudaMemcpy(&value,counter,sizeof(value),cudaMemcpyDeviceToHost),"read replayed counter");
        if(value!=3)throw std::runtime_error("captured work was executed excessively");
        std::puts("CAPTURE_ROLLBACK_PASS before=0 fallback=1 two_replays_total=3");
    }
    checkCuda(cudaFree(counter),"release counter");
}

