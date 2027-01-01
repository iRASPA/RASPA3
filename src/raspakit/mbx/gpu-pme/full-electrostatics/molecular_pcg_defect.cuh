// Included from molecular_pcg.cuh in namespace molecular_pcg.
// The inner PCG solves A delta = r in float. Real-space contractions,
// transformations, preconditioning and Krylov vectors use float. Keep the
// existing periodic FFT operator, scalar reductions, outer iterate and true
// residual in double. Stop only on a fresh application of the original A.
#pragma once

struct DefectCounters {
    int innerSteps{}, corrections{}, fallbacks{};
};
inline thread_local DefectCounters lastDefect;

namespace defect {
struct Vectors {
    float *p,*ap,*r,*z,*delta;
};

template<int Sites,bool init>
__global__ void precondition(int molecules,const double* inverse,const double* rhs,
                             Vectors v,const Scalars* s,const int* active) {
    if(active) molecules=*active/Sites;
    constexpr int dim=3*Sites;
    const int warp=threadIdx.x/32, row=threadIdx.x%32, mol=blockIdx.x*(threads/32)+warp;
    if(mol>=molecules || (!init && s->progress.stopped)) return;
    const int first=mol*dim;
    const double* factor=inverse+size_t(first)*dim;
    __shared__ float a[threads/32][dim], b[threads/32][dim];
    if(row<dim) {
        const int i=first+row;
        if constexpr(init) {
            v.delta[i]=0.f;
            v.r[i]=float(rhs[i]);
        } else {
            const float step=s->pap>0. ? float(s->rho/s->pap) : CUDART_NAN_F;
            v.delta[i]+=step*v.p[i];
            v.r[i]-=step*v.ap[i];
        }
        a[warp][row]=v.r[i];
    }
    __syncwarp();
    if(row<dim) {
        float t=0;
        for(int j=0;j<=row;++j) t+=float(factor[row*dim+j])*a[warp][j];
        b[warp][row]=t;
    }
    __syncwarp();
    if(row<dim) {
        float t=0;
        for(int j=row;j<dim;++j) t+=float(factor[j*dim+row])*b[warp][j];
        v.z[first+row]=t;
        if constexpr(init) v.p[first+row]=t;
    }
}

static __global__ void products(int dims,Vectors v,double2* partial,const int* active) {
    if(active) dims=3*(*active);
    const int i=blockIdx.x*threads+threadIdx.x;
    double2 val=make_double2(0.,0.);
    if(i<dims) val=make_double2(double(v.r[i])*v.r[i],double(v.r[i])*v.z[i]);
    val=reduceBlock(val);
    if(!threadIdx.x) partial[blockIdx.x]=val;
}

static __global__ void scaleDirection(int dims,const double* pol,Vectors v,double* physical,const int* active) {
    if(active) dims=3*(*active);
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<dims) physical[i]=sqrtf(float(pol[i/3]))*v.p[i];
}

template<class Pair>
__global__ void realSpace(int n,const Pair* pairs,const int* counts,const double3* physical,
                          float* field,const int* active) {
    if(active) n=*active;
    const int i=blockIdx.x, t=threadIdx.x;
    if(i>=n) return;
    float x=0,y=0,z=0;
    for(int j=t;j<counts[i];j+=threads) {
        const Pair p=pairs[size_t(i)*n+j];
        const double3 u=physical[p.source];
        const float a=float(p.r.x),b=float(p.r.y),c=float(p.r.z),iso=float(p.iso);
        const float v=float(p.radial)*(a*float(u.x)+b*float(u.y)+c*float(u.z));
        x+=v*a-iso*float(u.x);
        y+=v*b-iso*float(u.y);
        z+=v*c-iso*float(u.z);
    }
    __shared__ float3 partial[threads/32];
    for(int d=16;d;d/=2) {
        x+=__shfl_down_sync(0xffffffffu,x,d);
        y+=__shfl_down_sync(0xffffffffu,y,d);
        z+=__shfl_down_sync(0xffffffffu,z,d);
    }
    if(!(t%32)) partial[t/32]=make_float3(x,y,z);
    __syncthreads();
    if(!t) {
        for(int j=1;j<threads/32;++j) {
            x+=partial[j].x; y+=partial[j].y; z+=partial[j].z;
        }
        field[3*i]=x; field[3*i+1]=y; field[3*i+2]=z;
    }
}

static __global__ void combine(int dims,const double* pol,const double* physical,const double* rec,
                               float self,Vectors v,double2* partial,const int* active) {
    if(active) dims=3*(*active);
    const int i=blockIdx.x*threads+threadIdx.x;
    double2 val=make_double2(0.,0.);
    if(i<dims) {
        const float field=v.ap[i]+float(rec[i])+self*float(physical[i]);
        v.ap[i]=v.p[i]-sqrtf(float(pol[i/3]))*field;
        val.x=double(v.ap[i])*v.p[i];
    }
    val=reduceBlock(val);
    if(!threadIdx.x) partial[blockIdx.x]=val;
}

static __global__ void curvature(int blocks,const double2* partial,Scalars* s) {
    double2 val=make_double2(0.,0.);
    for(int i=threadIdx.x;i<blocks;i+=threads) val.x+=partial[i].x;
    val=reduceBlock(val);
    if(!threadIdx.x) s->pap=val.x;
}

static __global__ void nextDirection(int dims,Vectors v,const Scalars* s,const int* active) {
    if(active) dims=3*(*active);
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<dims && !s->progress.stopped) v.p[i]=v.z[i]+float(s->beta)*v.p[i];
}

static __global__ void correct(int dims,double* x,const float* delta) {
    const int i=blockIdx.x*threads+threadIdx.x;
    if(i<dims) x[i]+=double(delta[i]);
}

template<int Sites,class Work,class Matvec,class Dot,class Residual>
bool refine(Work& w,int n,double tolerance,double self,int maxiter,Matvec matvec,Dot dot,Residual buildResidual,
            bool batch,int* iterations,double* residual,bool deviceChecks,bool firstPME) {
    using full_electrostatics::checkCuda;
    auto& ws=w.pcg;
    const int dims=3*n, blocks=(dims+threads-1)/threads;
    const int capacity=ws.graphCount ? ws.graphSites : n;
    const size_t stride=3*size_t(capacity);
    ws.inner.reserve(5*stride);
    ws.initial.reserve(dims);
    float* a=ws.inner.p;
    const Vectors v{a,a+stride,a+2*stride,a+3*stride,a+4*stride};
    const bool split=mbx_gpu::inductionStreamOverlap;
    auto& streams=w.inductionStreams;
    auto& graph=ws.innerGraph;
    Scalars* s=ws.scalars.p;
    const int polling=pcg_graph::pollInterval();
    auto step=[&](cudaStream_t stream) {
        const int* active=stream ? ws.graphCount : nullptr;
        const int sites=active ? capacity : n;
        const int nd=3*sites, nb=(nd+threads-1)/threads, nm=sites/Sites;
        scaleDirection<<<nb,threads,0,stream>>>(nd,w.pol.p,v,w.physical.p,active);
        auto real=[&](cudaStream_t child) {
            realSpace<<<sites,threads,0,child>>>(sites,w.pairs.p,w.neighbor_count.p,
                    reinterpret_cast<const double3*>(w.physical.p),v.ap,active);
        };
        auto join=[&] {
            combine<<<nb,threads,0,stream>>>(nd,w.pol.p,w.physical.p,w.rec_field.p,float(self),v,ws.partial.p,active);
        };
        streams.apply(split,[&] {
            if constexpr(Sites==3)
                w.reciprocal.apply(nullptr,w.physical.p,nullptr,w.rec_field.p,stream,sites,active);
            else
                w.reciprocal.apply(nullptr,w.physical.p,nullptr,w.rec_field.p,stream);
        },real,join,[&] { real(stream); join(); },stream,firstPME);
        curvature<<<1,threads,0,stream>>>(nb,ws.partial.p,s);
        precondition<Sites,false><<<(nm+threads/32-1)/(threads/32),threads,0,stream>>>(
            nm,ws.inverse.p,nullptr,v,s,active);
        products<<<nb,threads,0,stream>>>(nd,v,ws.partial.p,active);
        finish<false><<<1,threads,0,stream>>>(nb,ws.partial.p,s,tolerance);
        nextDirection<<<nb,threads,0,stream>>>(nd,v,s,active);
    };
    bool graphReady=false;
    if(pcg_graph::requested() && !streams.detailedProfiling()) {
        pcg_graph::Key key{capacity,split,self,tolerance,w.reciprocal.graphGeneration,
            {w.pol.p,w.physical.p,w.rec_field.p,w.pairs.p,w.neighbor_count.p,ws.inner.p,
             ws.scalars.p,ws.inverse.p,ws.partial.p,ws.graphCount}};
        key.firstPME=firstPME;
        graphReady=graph.prepare(key,w.reciprocal,step);
    }
    checkCuda(cudaMemcpy(ws.initial.p,w.mu.p,dims*sizeof(double),cudaMemcpyDeviceToDevice),
              "back up FP64 molecular dipoles");
    const long long limit=static_cast<long long>(maxiter)+1;
    double prior=std::numeric_limits<double>::infinity();
    // Refresh before accumulated FP32 recurrence error can mask the remaining defect.
    // An exhausted or ill-conditioned inner solve retries the original FP64 algorithm.
    constexpr int interval=8;
    while(lastDefect.innerSteps<limit) {
        const int nmol=n/Sites;
        precondition<Sites,true><<<(nmol+threads/32-1)/(threads/32),threads>>>(
            nmol,ws.inverse.p,w.residual.p,v,s,nullptr);
        products<<<blocks,threads>>>(dims,v,ws.partial.p,nullptr);
        // The FP32 copy of the residual can have a norm below the tolerance where that of the FP64 residual is not.
        // After a correction the FP64 norm is known to have failed: take a step whatever the copy gives. Of the first
        // residual it is not known: a component rounds off by 2^-24 and the squared norm by 2^-23, so that only a copy
        // below the tolerance by 2^-22 is converged. With the tolerance itself a solve that had to go on could stop
        // here without a step: it was given up, with the corrections made so far, and done anew in FP64.
        const double stop=lastDefect.corrections ? 0.0 : tolerance*(1.0-std::ldexp(1.0,-22));
        finish<true><<<1,threads>>>(blocks,ws.partial.p,s,stop);
        Progress state{};
        int count=int(std::min<long long>(interval,limit-lastDefect.innerSteps));
        for(int j=0;j<count;) {
            const bool pair=polling ? polling==2 : (batch && j);
            // Test convergence on the device at each step. The first batch ends at
            // the FP64 residual check even if the usual device batch is longer.
            const int group=deviceChecks && !polling ? (lastDefect.innerSteps==0 ? count-j : std::min(2,count-j))
                                         : std::min(pair ? 2 : 1,count-j);
            for(int k=0;k<group;++k) {
                if(graphReady) { graph.launch(split); streams.countGraphReplay(split); }
                else step(nullptr);
            }
            j+=group;
            checkCuda(cudaMemcpy(&state,&s->progress,sizeof(state),cudaMemcpyDeviceToHost),
                      "read FP32 inner PCG progress");
            graph.poll();
            if(state.stopped) break;
        }
        lastDefect.innerSteps+=state.iterations;
        if(!std::isfinite(state.residual)) break;
        correct<<<blocks,threads>>>(dims,w.mu.p,v.delta);
        ++lastDefect.corrections;
        matvec(w.mu.p);
        buildResidual();
        dot(w.residual.p,w.residual.p,&s->pap);
        checkCuda(cudaMemcpy(residual,&s->pap,sizeof(double),cudaMemcpyDeviceToHost),
                  "certify corrected dipoles with FP64 operator");
        if(!std::isfinite(*residual)) break;
        if(*residual<tolerance) {
            *iterations=lastDefect.innerSteps;
            return true;
        }
        if(!state.iterations || *residual>=prior) break;
        prior=*residual;
    }
    ++lastDefect.fallbacks;
    checkCuda(cudaMemcpy(w.mu.p,ws.initial.p,dims*sizeof(double),cudaMemcpyDeviceToDevice),
              "restore FP64 molecular dipoles");
    matvec(w.mu.p);
    buildResidual();
    return false;
}
} // namespace defect
