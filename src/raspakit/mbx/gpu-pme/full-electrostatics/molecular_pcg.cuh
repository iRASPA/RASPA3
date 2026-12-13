// Molecular block-Jacobi preconditioning for the symmetrized, periodic dipole equation.
// The block uses only intramolecular real-space tensors. All matvecs retain complete
// intermolecular coupling, the reciprocal mesh, self terms and the original RHS.
#pragma once
#include "../molecular_pcg.h"
#include "device_workspace.cuh"
#include "pcg_iteration_graph.cuh"
#include "../induction_stream_overlap.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <type_traits>

namespace molecular_pcg {
using full_electrostatics::Buffer;
constexpr int threads = 128;

struct Progress {
    double residual;
    int iterations, stopped;
};
struct Scalars {
    double rho, pap, beta;
    Progress progress;
};

#include "pcg_conditional.cuh"
#include "pcg_neighbor.cuh"

struct Workspace {
    Buffer<double> inverse, z;
    Buffer<double2> partial;
    Buffer<Scalars> scalars;
    Buffer<float> inner;
    Buffer<double> initial;
    pcg_graph::Iteration innerGraph{"fp32-inner"};
    // Only the CO2 GCMC route sets an active-site count. Water and native launches retain their original shape.
    Buffer<int> activeCount;
    const int* graphCount=nullptr;
    int graphSites=0, uploadedSites=0;
    int recentIterations[8]{};
    int recentCount=0, recentCursor=0;
    double lastTolerance=0.0;
    void reserve(int dimensions, int blockSize) {
        inverse.reserve(size_t(dimensions)*blockSize);
        z.reserve(dimensions);
        partial.reserve((dimensions+threads-1)/threads);
        scalars.reserve(1);
    }
};

struct Statistics {
    unsigned long long calls{}, iterations{}, residualReplacements{}, geometryGuessCalls{}, deviceChecks{};
    double largestResidual{};
    ~Statistics() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if (calls && flag && std::strcmp(flag,"1")==0)
            std::fprintf(stderr,"MBX_GPU_MOLECULAR_PCG calls=%llu iterations=%llu max_true_residual2=%.17g residual_replacements=%llu\n",
                         calls,iterations,largestResidual,residualReplacements);
        if (geometryGuessCalls && flag && std::strcmp(flag,"1")==0)
            std::fprintf(stderr,"MBX_GPU_INDUCTION_GEOMETRY_GUESS calls=%llu\n",geometryGuessCalls);
    }
};
inline thread_local Statistics statistics;

template<int Sites,class Pair>
__global__ void prepare(int n, const Pair* pairs, const int* counts, const double* pol, double* inverse, const unsigned char* same) {
    if (same && same[blockIdx.x]) return;
    constexpr int dim=3*Sites;
    __shared__ double lower[dim][dim];
    __shared__ bool good;
    const int first=Sites*blockIdx.x, lane=threadIdx.x;
    for(int index=lane;index<dim*dim;index+=blockDim.x) {
        const int row=index/dim, col=index%dim, i=first+row/3, j=first+col/3;
        double value=(row==col) ? 1.0 : 0.0;
        if(row>col && i!=j && pol[i]>0.0 && pol[j]>0.0) {
            // The real-space kernel compacts each row in ascending source order.
            const Pair* list=pairs+size_t(i)*n;
            int start=0, end=counts[i];
            while(start<end) {
                const int mid=start+(end-start)/2;
                if(list[mid].source<j) start=mid+1;
                else end=mid;
            }
            if(start<counts[i] && list[start].source==j) {
                const Pair pair=list[start];
                const double d[3]={pair.r.x,pair.r.y,pair.r.z};
                const double t=pair.radial*d[row%3]*d[col%3]-(row%3==col%3 ? pair.iso : 0.0);
                value=-sqrt(pol[i])*sqrt(pol[j])*t;
            }
        }
        lower[row][col]=value;
    }
    __syncthreads();
    if (lane==0) {
        good=true;
        for(int j=0;j<dim && good;++j) {
            double pivot=lower[j][j];
            for(int k=0;k<j;++k) pivot-=lower[j][k]*lower[j][k];
            // If a strongly distorted molecule makes its incomplete block indefinite,
            // the identity is a deterministic SPD preconditioner for this molecule.
            if(!(pivot>1e-10) || !isfinite(pivot)) { good=false; break; }
            lower[j][j]=sqrt(pivot);
            for(int i=j+1;i<dim;++i) {
                double v=lower[i][j];
                for(int k=0;k<j;++k) v-=lower[i][k]*lower[j][k];
                lower[i][j]=v/lower[j][j];
            }
        }
    }
    __syncthreads();
    if(lane<dim) {
        // Store L^-1. Applying (L^-1)^T L^-1 keeps the operator symmetric.
        double column[dim];
        for(int i=0;i<dim;++i) {
            double v=(i==lane);
            if(good) {
                for(int j=0;j<i;++j) v-=lower[i][j]*column[j];
                v/=lower[i][i];
            }
            column[i]=v;
            inverse[(size_t(blockIdx.x)*dim+i)*dim+lane]=v;
        }
    }
}

template<int Sites>
__global__ void apply(int nmol,const double* inverse,const double* r,double* z,const int* active=nullptr,
                     const Scalars* state=nullptr,const double* p=nullptr,const double* ap=nullptr,
                     double* mu=nullptr,double* residual=nullptr,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active) nmol=*active/Sites;
    constexpr int dim=Sites*3;
    constexpr int molPerBlock=threads/32;
    __shared__ double transformed[molPerBlock][dim];
    const int warp=threadIdx.x/32, row=threadIdx.x%32, mol=blockIdx.x*molPerBlock+warp;
    if(mol>=nmol) return;
    const size_t offset=size_t(mol)*dim;
    if(state) {
        if(row<dim && !state->progress.stopped) {
            const int i=offset+row;
            const double step=state->pap>0.0 ? state->rho/state->pap : CUDART_NAN;
            mu[i]+=step*p[i];
            residual[i]-=step*ap[i];
        }
        __syncwarp();
    }
    const double* factor=inverse+offset*dim;
    if(row<dim) {
        double sum=0;
        for(int j=0;j<=row;++j) sum+=factor[row*dim+j]*r[offset+j];
        transformed[warp][row]=sum;
    }
    __syncwarp();
    if(row<dim) {
        double sum=0;
        for(int j=row;j<dim;++j) sum+=factor[j*dim+row]*transformed[warp][j];
        z[offset+row]=sum;
    }
}

__device__ inline double2 reduceBlock(double2 v) {
    __shared__ double2 shared[threads/32];
    const int lane=threadIdx.x%32, warp=threadIdx.x/32;
    for(int d=16;d;d/=2) {
        v.x+=__shfl_down_sync(0xffffffffu,v.x,d);
        v.y+=__shfl_down_sync(0xffffffffu,v.y,d);
    }
    if(lane==0) shared[warp]=v;
    __syncthreads();
    if(warp==0) {
        v=(lane<threads/32 ? shared[lane] : make_double2(0,0));
        for(int d=16;d;d/=2) {
            v.x+=__shfl_down_sync(0xffffffffu,v.x,d);
            v.y+=__shfl_down_sync(0xffffffffu,v.y,d);
        }
    }
    return v;
}

static __global__ void innerProducts(int dims,const double* r,const double* z,double2* sums,const int* active=nullptr,
                                     const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active) dims=3*(*active);
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    double2 v=make_double2(0,0);
    if(i<dims) v=make_double2(r[i]*r[i],r[i]*z[i]);
    v=reduceBlock(v);
    if(threadIdx.x==0) sums[blockIdx.x]=v;
}

template<bool initial>
__global__ void finish(int blocks,const double2* sums,Scalars* s,double tolerance) {
    if constexpr (!initial) {
        if(s->progress.stopped) return;
    }
    double2 v=make_double2(0,0);
    for(int i=threadIdx.x;i<blocks;i+=blockDim.x) {
        v.x+=sums[i].x;
        v.y+=sums[i].y;
    }
    v=reduceBlock(v);
    if(threadIdx.x==0 && (initial || !s->progress.stopped)) {
        const bool done=!(v.x>=tolerance) || !(v.y>0.0) || !isfinite(v.y);
        s->beta=(initial || done) ? 0.0 : v.y/s->rho;
        s->rho=v.y;
        s->progress={v.x,initial ? 0 : s->progress.iterations+1,done};
    }
}

static __global__ void update(int dims,const Scalars* s,const double* p,const double* ap,double* mu,double* r,const int* active=nullptr) {
    if(s->progress.stopped) return;
    if(active) dims=3*(*active);
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) {
        const double step=s->pap>0.0 ? s->rho/s->pap : CUDART_NAN;
        mu[i]+=step*p[i];
        r[i]-=step*ap[i];
    }
}
static __global__ void direction(int dims,const Scalars* s,const double* z,double* p,const int* active=nullptr) {
    if(s->progress.stopped) return;
    if(active) dims=3*(*active);
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) p[i]=z[i]+s->beta*p[i];
}

#include "molecular_pcg_defect.cuh"

// M depends only on the current intramolecular geometry and polarizabilities.
template<int Sites,class Work>
void factorMolecules(Work& w,int n,const unsigned char* same=nullptr) {
    w.pcg.reserve(3*n,3*Sites);
    prepare<Sites><<<n/Sites,threads>>>(n,w.pairs.p,w.neighbor_count.p,w.pol.p,w.pcg.inverse.p,same);
}

// At entry mu contains b = sqrt(alpha) E_perm. The saved factor also supplies
// the preconditioner for the ensuing solve at this same configuration.
template<int Sites,class Work>
void molecularGuess(Work& w,int n,const unsigned char* same=nullptr) {
    factorMolecules<Sites>(w,n,same);
    const int blocks=(n/Sites+threads/32-1)/(threads/32);
    apply<Sites><<<blocks,threads>>>(n/Sites,w.pcg.inverse.p,w.mu.p,w.pcg.z.p);
    full_electrostatics::checkCuda(cudaMemcpy(w.mu.p,w.pcg.z.p,3*n*sizeof(double),cudaMemcpyDeviceToDevice),
                                   "initialize dipoles from current molecular blocks");
}

template<int Sites,class Work,class Matvec,class Dot,class Residual>
void solve(Work& w,int n,double tolerance,double self,int maxiter,Matvec matvec,Dot dot,Residual buildResidual,
           bool batch,int* iterations,double* residual,bool factorReady=false, bool deviceChecks=false,
           bool fuseUpdate=false, bool firstPME=false,
           ConditionalPCG* loop=nullptr, NeighborPCG* shell=nullptr) {
    const int dims=3*n, nmol=n/Sites, blocks=(dims+threads-1)/threads;
    Workspace& ws=w.pcg;
    if (!factorReady) factorMolecules<Sites>(w,n);
    if constexpr(Sites==4) {
        if(shell) shell->build(n,w.pairs.p,w.neighbor_count.p,w.pol.p);
    }
    lastDefect={};
    if(mbx_gpu::fp32DefectCorrection &&
       defect::refine<Sites>(w,n,tolerance,self,maxiter,matvec,dot,buildResidual,batch,iterations,residual,deviceChecks,firstPME)) {
        ++statistics.calls;
        if(deviceChecks && pcg_graph::pollInterval()==0) ++statistics.deviceChecks;
        statistics.iterations+=*iterations;
        if(*residual>statistics.largestResidual) statistics.largestResidual=*residual;
        return;
    }
    const int applyBlocks=(nmol+threads/32-1)/(threads/32);
    const int capacity=ws.graphCount ? ws.graphSites : n;
    const int graphDims=3*capacity, graphMol=capacity/Sites;
    const int graphBlocks=(graphDims+threads-1)/threads;
    const int graphApply=(graphMol+threads/32-1)/(threads/32);
    Scalars* s=ws.scalars.p;
    const bool split=mbx_gpu::inductionStreamOverlap;
    const int polling=pcg_graph::pollInterval();
    const bool adaptive=deviceChecks && polling==0;
    const int* stopped=adaptive ? &s->progress.stopped : nullptr;
    auto products=[&](cudaStream_t stream=nullptr, bool advance=false, const int* stopFlag=nullptr) {
        const bool capturing=stream && ws.graphCount;
        apply<Sites><<<capturing ? graphApply : applyBlocks,threads,0,stream>>>(
            capturing ? graphMol : nmol,ws.inverse.p,w.residual.p,ws.z.p,capturing ? ws.graphCount : nullptr,
            advance ? ws.scalars.p : nullptr,w.p.p,w.ap.p,w.mu.p,w.residual.p,stopFlag);
        if constexpr(Sites==4) {
            if(shell) shell->correct(n,w.pairs.p,w.pol.p,ws.inverse.p,ws.z.p,stream,stopFlag);
        }
        innerProducts<<<capturing ? graphBlocks : blocks,threads,0,stream>>>(
            capturing ? graphDims : dims,w.residual.p,ws.z.p,ws.partial.p,capturing ? ws.graphCount : nullptr,stopFlag);
    };
    auto queue=[&](cudaStream_t stream) {
        if constexpr (std::is_invocable_v<Matvec,const double*,cudaStream_t,const int*>)
            matvec(w.p.p,stream,stopped);
        else
            matvec(w.p.p,stream);
        if constexpr (std::is_invocable_v<Dot,const double*,const double*,double*,cudaStream_t,const int*>)
            dot(w.p.p,w.ap.p,&s->pap,stream,stopped);
        else
            dot(w.p.p,w.ap.p,&s->pap,stream);
        const bool capturing=stream && ws.graphCount;
        const int nd=capturing ? graphDims : dims, nb=capturing ? graphBlocks : blocks;
        const int* active=capturing ? ws.graphCount : nullptr;
        if(!fuseUpdate) update<<<nb,threads,0,stream>>>(nd,s,w.p.p,w.ap.p,w.mu.p,w.residual.p,active);
        products(stream,fuseUpdate,stopped);
        // Padded reduction blocks write exactly zero, including inactive lanes.
        finish<false><<<1,threads,0,stream>>>(nb,ws.partial.p,s,tolerance);
        direction<<<nb,threads,0,stream>>>(nd,s,ws.z.p,w.p.p,active);
    };
    if(loop && (!pcg_graph::requested() || polling || w.inductionStreams.detailedProfiling()))
        throw std::invalid_argument("Conditional PCG requires CUDA Graph, automatic polling and no stream profiling");
    bool graphReady=false;
    pcg_graph::Key key{};
    if(pcg_graph::requested() && !w.inductionStreams.detailedProfiling()){
        const unsigned long long generation =
            (w.reciprocal.graphGeneration << 3) |
            (static_cast<unsigned long long>(adaptive) << 2) |
            (static_cast<unsigned long long>(fuseUpdate) << 1) |
            static_cast<unsigned long long>(firstPME);
        key=pcg_graph::Key{capacity,split,self,tolerance,generation,
            {w.pol.p,w.physical.p,w.rec_field.p,w.pairs.p,w.neighbor_count.p,
             split ? w.inductionStreams.parts.p : nullptr,w.p.p,w.ap.p,w.mu.p,w.residual.p,w.partial.p,
             ws.scalars.p,ws.z.p,ws.inverse.p,ws.partial.p,ws.graphCount,
             shell ? shell->indices.p : nullptr, shell ? shell->sizes.p : nullptr,
             shell ? shell->intermediate.p : nullptr}};
        if(!loop) graphReady=w.iterationGraph.prepare(key,w.reciprocal,queue);
    }
    if(ws.lastTolerance!=tolerance) {
        ws.recentCount=ws.recentCursor=0;
        ws.lastTolerance=tolerance;
    }
    int firstGroup=1;
    if(adaptive && ws.recentCount>0) {
        int minRecent=ws.recentIterations[0];
        for(int k=1;k<ws.recentCount;++k) minRecent=std::min(minRecent,ws.recentIterations[k]);
        firstGroup=std::clamp(minRecent,1,11);
    }
    const long long limit=static_cast<long long>(maxiter)+1; // The native solver permits steps numbered 0 through maxiter.
    *iterations=0;
    bool replacing=false;
    auto queueTrueResidual=[&] {
        matvec(w.mu.p);
        buildResidual();
        dot(w.residual.p,w.residual.p,&s->pap);
    };
    while(true) {
        products();
        // On replacement the independently reduced physical residual has already failed
        // the tolerance. Take one correction even if the other reduction rounds below it.
        finish<true><<<1,threads>>>(blocks,ws.partial.p,s,replacing ? 0.0 : tolerance);
        full_electrostatics::checkCuda(cudaMemcpy(w.p.p,ws.z.p,dims*sizeof(double),cudaMemcpyDeviceToDevice),
                                       "initialize molecular PCG direction");
        const long long remaining=limit-*iterations;
        long long scheduled=0;
        Progress state{};
        double verifiedNorm2=0.0;
        if(loop) {
            loop->prepare(key,w.reciprocal,queue,s,remaining);
            loop->launch();
            // The loop guard preserves the first converged iterate, including
            // a warm start already below tolerance. No host poll is needed
            // before verifying it. A failed recurrence still fails below.
            queueTrueResidual();
            const Scalars result=loop->readVerified(s);
            state=result.progress;
            verifiedNorm2=result.pap;
            for(int j=0;j<state.iterations;++j) w.inductionStreams.countGraphReplay(split);
            w.iterationGraph.poll();
        } else while(scheduled<remaining) {
            const bool pair=polling ? polling==2 : (batch && scheduled);
            // Convergence is tested on the device each iteration. The update,
            // direction and finish kernels freeze the first converged iterate.
            // Only the readback is delayed. Never exceed the iteration budget.
            const int group=adaptive ? ((scheduled || replacing) ? 1 : firstGroup) : (pair ? 2 : 1);
            const int count=int(std::min<long long>(group,remaining-scheduled));
            for(int i=0;i<count;++i) {
                if(graphReady){
                    w.iterationGraph.launch(split);
                    w.inductionStreams.countGraphReplay(split);
                } else queue(nullptr);
            }
            scheduled+=count;
            full_electrostatics::checkCuda(cudaMemcpy(&state,&s->progress,sizeof(state),cudaMemcpyDeviceToHost),
                                           "read molecular PCG convergence");
            w.iterationGraph.poll();
            if(state.stopped) break;
        }
        *iterations+=state.iterations;
        *residual=state.residual;
        if(!std::isfinite(*residual) || !(*residual<tolerance)) break;

        // Recurrence convergence is only a candidate. Independently compute b-Ax using
        // the full periodic operator at the current iterate and the original RHS.
        if(loop) *residual=verifiedNorm2;
        else {
            queueTrueResidual();
            full_electrostatics::checkCuda(cudaMemcpy(residual,&s->pap,sizeof(double),cudaMemcpyDeviceToHost),
                                           "verify molecular PCG true residual");
        }
        if(!std::isfinite(*residual) || *residual<tolerance || *iterations>=limit ||
           (replacing && state.iterations==0)) break;
        // The residual gap crossed the stopping boundary. Keep x, reset r to the
        // independently computed b-Ax, and start a new conjugate sequence with z=M^-1r.
        ++statistics.residualReplacements;
        replacing=true;
    }
    if(adaptive && std::isfinite(*residual) && *residual<tolerance) {
        ws.recentIterations[ws.recentCursor]=*iterations;
        ws.recentCursor=(ws.recentCursor+1)%8;
        if(ws.recentCount<8) ++ws.recentCount;
    }
    ++statistics.calls;
    if(adaptive) ++statistics.deviceChecks;
    statistics.iterations+=*iterations;
    if(*residual>statistics.largestResidual) statistics.largestResidual=*residual;
}
} // namespace molecular_pcg
