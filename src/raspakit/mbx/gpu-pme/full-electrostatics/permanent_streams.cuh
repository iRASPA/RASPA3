#pragma once
// A real-space kernel writes its own scratch. The default stream keeps the
// cuFFT plans, reciprocal potential and reciprocal field. Match the original
// accumulation order when joining them, including the Ewald self correction.
__global__ void joinPermanentFields(int n, const double4* real, double* phi, double3* field) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    const double4 f=real[i];
    phi[i]+=f.w;
    field[i].x+=f.x;
    field[i].y+=f.y;
    field[i].z+=f.z;
}

struct PermanentStreams {
    cudaStream_t stream{};
    cudaEvent_t ready{}, done{};
    Buffer<double4> parts;
    PermanentStreams()=default;
    PermanentStreams(const PermanentStreams&)=delete;
    PermanentStreams& operator=(const PermanentStreams&)=delete;
    ~PermanentStreams() {
        if (stream) { cudaStreamSynchronize(stream); cudaStreamDestroy(stream); }
        if (ready) cudaEventDestroy(ready);
        if (done) cudaEventDestroy(done);
    }
    void prepare(int n) {
        parts.reserve(n);
        if (!stream) check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking),"permanent real stream");
        if (!ready) check(cudaEventCreateWithFlags(&ready,cudaEventDisableTiming),"permanent fork event");
        if (!done) check(cudaEventCreateWithFlags(&done,cudaEventDisableTiming),"permanent join event");
        check(cudaEventRecord(ready,nullptr),"permanent input readiness");
        check(cudaStreamWaitEvent(stream,ready,0),"permanent real inputs");
    }
    template<class Real, class Reciprocal>
    void apply(int n, Real real, Reciprocal reciprocal, double* phi, double3* field) {
        prepare(n);
        try {
            real(stream,parts.p);
            check(cudaPeekAtLastError(),"permanent real branch");
            check(cudaEventRecord(done,stream),"permanent real completion");
            reciprocal();
            check(cudaStreamWaitEvent(nullptr,done,0),"permanent field join");
            joinPermanentFields<<<(n+127)/128,128>>>(n,parts.p,phi,field);
            check(cudaPeekAtLastError(),"sum permanent fields");
        } catch (...) {
            cudaStreamSynchronize(stream);
            throw;
        }
    }
};
