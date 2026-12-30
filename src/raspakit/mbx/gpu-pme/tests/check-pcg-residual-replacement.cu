// Production PCG kernels on a small SPD system (A=I, b=e_0). Deliberately seed
// a residual gap to exercise true-residual replacement independently of GPU rounding.
//
// This check is behind the solver it tests and does not build against it. 'molecular_pcg::solve' has since taken
// a fourth argument (the self term), calls the product and the dot product with a stream and a stop flag as well,
// and reads fields of the workspace that 'Work' below does not have ('inductionStreams', 'iterationGraph',
// 'reciprocal', 'physical', 'rec_field', 'partial'; see the workspaces of full_water.cu and full_co2.cu). It
// has to be brought up to that interface with the CUDA toolchain at hand, which builds it and runs it.
#include <math_constants.h>
#include "../full-electrostatics/molecular_pcg.cuh"
#include <array>
#include <limits>
#include <stdexcept>
#include <cstdio>

using full_electrostatics::Buffer;
using full_electrostatics::checkCuda;
struct Pair { double3 r; double radial,iso; int source; };
struct Work {
    Buffer<double> mu,p,ap,residual,pol;
    Buffer<Pair> pairs;
    Buffer<int> neighbor_count;
    molecular_pcg::Workspace pcg;
};
enum class Fault { none, negativeCurvature, nonfiniteTrueResidual, constantGap };

__global__ void product(const double* a,const double* b,double* value) {
    double s=0;
    for(int j=0;j<9;++j) s+=a[j]*b[j];
    *value=s;
}
__global__ void multiply(const double* v,double sign,double* out) {
    const int i=threadIdx.x;
    if(i<9) out[i]=sign*v[i];
}
__global__ void rebuild(const double* ap,double first, bool constant,double* r) {
    const int i=threadIdx.x;
    if(i<9) r[i]=(i==0 ? first : 0.0) - (constant ? 0.0 : ap[i]);
}

void run(bool batched,double guess,double firstResidual,int maxiter, Fault fault,int steps,
         int replacements,int checks,bool converged) {
    Work w;
    constexpr int dims=9;
    std::array<double,9> x{},r{};
    x[0]=guess; r[0]=firstResidual;
    w.mu.upload(x.data(),dims); w.residual.upload(r.data(),dims);
    w.ap.reserve(dims); w.p.reserve(dims);
    const double pol[3]={1,1,1};
    const int counts[3]={};
    w.pol.upload(pol,3); w.neighbor_count.upload(counts,3); w.pairs.reserve(9);

    const auto before=molecular_pcg::statistics.residualReplacements;
    int iterations=-1,verified=0;
    double residual=-1;
    auto matvec=[&](const double* v) {
        multiply<<<1,32>>>(v,fault==Fault::negativeCurvature ? -1.0 : 1.0,w.ap.p);
    };
    auto dot=[](const double* a,const double* b,double* value){product<<<1,1>>>(a,b,value);};
    auto residualAtX=[&] {
        ++verified;
        rebuild<<<1,32>>>(w.ap.p,fault==Fault::nonfiniteTrueResidual ?
                         std::numeric_limits<double>::quiet_NaN() : 1.0, fault==Fault::constantGap,w.residual.p);
    };
    molecular_pcg::solve<3>(w,3,1e-26,maxiter,matvec,dot,residualAtX,batched,&iterations,&residual);
    const auto replaced=molecular_pcg::statistics.residualReplacements-before;
    checkCuda(cudaMemcpy(x.data(),w.mu.p,dims*sizeof(double),cudaMemcpyDeviceToHost),"read test solution");
    const bool accepted=std::isfinite(residual) && residual<1e-26;
    if(iterations!=steps || replaced!=static_cast<unsigned>(replacements) || verified!=checks ||
       accepted!=converged || (converged && x[0]!=1.0))
        throw std::runtime_error("unexpected convergence, true residual, replacement count, or budget");
    std::printf("batched=%d fault=%d steps=%d replacements=%llu true_checks=%d residual2=%.17g ok=%d\n",
                batched,int(fault),iterations,replaced,verified,residual,accepted);
}

int main() {
    for(bool batch : {false,true}) {
        run(batch,0.,1.,1,Fault::none,1,0,1,true);
        run(batch,1.,0.,1,Fault::none,0,0,1,true);
        run(batch,0.,.5,1,Fault::none,2,1,2,true);
        run(batch,0.,0.,1,Fault::none,1,1,2,true);
        run(batch,0.,.5,1,Fault::constantGap,2,1,2,false);
        run(batch,0.,1.,1,Fault::negativeCurvature,1,0,0,false);
        run(batch,0.,1.,1,Fault::nonfiniteTrueResidual,1,0,1,false);
    }
}
