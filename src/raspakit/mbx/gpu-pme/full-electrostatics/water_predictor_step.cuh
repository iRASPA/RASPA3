#pragma once
// Convert only the long-range complement. Short-range Thole damping,
// including the water-specific intramolecular coefficients, cancels
// between the Ewald splittings. Series limits avoid subtracting 1/r^5.
__global__ void espPairs(int n,const TensorPair* src,const int* sizes,TensorPair* dst,double alpha,double cutoff) {
    const int i=blockIdx.x;
    for(int k=threadIdx.x;k<sizes[i];k+=blockDim.x) {
        const size_t idx=size_t(i)*n+k;
        TensorPair pair=src[idx];
        const auto r=pair.r;
        const double r2=r.x*r.x+r.y*r.y+r.z*r.z, d=sqrt(r2);
        double t1,t2;
        if(r2<1.e-6*cutoff*cutoff) {
            const auto c=water_esp::dampedContact(d,cutoff,0.,0.,0.);
            t1=c.isotropic; t2=c.radial;
        } else {
            const double u=d/cutoff;
            const auto k0=water_esp::radial(d,cutoff);
            t1=(k0.h-water_esp::splitIntegralOverX(u*u)/cutoff)/r2;
            t2=(3.*t1+k0.b2extra)/r2;
        }
        const double a3=alpha*alpha*alpha;
        pair.iso+=t1+a3*full_electrostatics::ewald_first(alpha*d);
        pair.radial+=t2+a3*alpha*alpha*full_electrostatics::ewald_second(alpha*d);
        dst[idx]=pair;
    }
}
__global__ void fp32Pairs(int n,const TensorPair* pairs,const int* counts,
                          const double3* v,const double3* recip,double self,const double* pol,
                          const double3* original,double3* out) {
    const int i=blockIdx.x;
    float x=0.f,y=0.f,z=0.f;
    for(int k=threadIdx.x;k<counts[i];k+=blockDim.x) {
        const TensorPair t=pairs[size_t(i)*n+k];
        const auto u=v[t.source];
        const float a=float(t.r.x),b=float(t.r.y),c=float(t.r.z);
        const float rd=float(t.radial)*(a*float(u.x)+b*float(u.y)+c*float(u.z));
        x+=rd*a-float(t.iso)*float(u.x);
        y+=rd*b-float(t.iso)*float(u.y);
        z+=rd*c-float(t.iso)*float(u.z);
    }
    __shared__ double scratch[threads/32];
    const double sx=block_sum(x,scratch), sy=block_sum(y,scratch), sz=block_sum(z,scratch);
    if(!threadIdx.x) {
        const auto q=original[i],p=v[i],b=recip[i];
        const double factor=sqrt(pol[i]);
        out[i]=make_double3(q.x-factor*(sx+b.x+self*p.x),q.y-factor*(sy+b.y+self*p.y),
                            q.z-factor*(sz+b.z+self*p.z));
    }
}
__global__ void selectGuess(int dims,const double* oldMu,const double* oldR,const double* norms,
                            double* mu,double* residual) {
    const int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<dims && !(isfinite(norms[1]) && norms[1]<norms[0])) {
        mu[i]=oldMu[i];residual[i]=oldR[i];
    }
}
// Solve A_approx * delta = b - A_native * mu0, not A_approx * mu = b.
// This protects a good warm start against the ESP quadrature error.
// Direction state is private. Restart native FP64 PCG after checking the
// candidate against the native operator, even for a tiny predicted residual.
void predictCorrection(Work& w,int n,const double* box,double alpha,double cutoff,double self,
                       double tolerance,bool esp) {
    auto& h=w.predictor;
    auto& pc=w.pcg;
    const int dim=3*n,blocks=(dim+threads-1)/threads,applyBlocks=(n/4+threads/32-1)/(threads/32);
    if(esp) {
        if(!h.alternate.tryReservePairs(n)) throw std::runtime_error("Insufficient ESP predictor workspace");
        h.espGrid.prepare(n,w.xyz.p,box,cutoff,h.esp);
        espPairs<<<n,threads>>>(n,w.pairs.p,w.neighbor_count.p,h.alternate.p,alpha,cutoff);
    }
    h.oldMu.reserve(dim);h.oldR.reserve(dim);h.direction.reserve(dim);h.norms.reserve(2);
    auto copy=[&](double* out,const double* in) {
        check(cudaMemcpyAsync(out,in,dim*sizeof(double),cudaMemcpyDeviceToDevice),"save predictor state");
    };
    copy(h.oldMu.p,w.mu.p);copy(h.oldR.p,w.residual.p);
    dot(w,dim,w.residual.p,w.residual.p,h.norms.p);
    auto* s=pc.scalars.p;
    auto products=[&]{
        molecular_pcg::apply<4><<<applyBlocks,threads>>>(n/4,pc.inverse.p,w.residual.p,pc.z.p);
        molecular_pcg::innerProducts<<<blocks,threads>>>(dim,w.residual.p,pc.z.p,pc.partial.p);
    };
    products();
    molecular_pcg::finish<true><<<1,threads>>>(blocks,pc.partial.p,s,tolerance);
    double* direction=h.direction.p;
    copy(direction,pc.z.p);
    constexpr int predictionSteps=4;
    for(int j=0;j<predictionSteps;++j) {
        scale<<<blocks,threads>>>(dim,w.pol.p,direction,w.physical.p);
        if(esp) {
            h.esp.apply(nullptr,w.physical.p,nullptr,w.rec_field.p);
            const double espSelf=water_esp::dipoleSelf/(cutoff*cutoff*cutoff);
            apply_field<false><<<n,threads>>>(n,h.alternate.p,w.neighbor_count.p,
                (double3*)w.physical.p,(double3*)w.rec_field.p,espSelf,w.pol.p,(double3*)direction,(double3*)w.ap.p);
        } else {
            w.reciprocal.mixedField(h.fp32,w.physical.p,w.rec_field.p);
            fp32Pairs<<<n,threads>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                (double3*)w.rec_field.p,self,w.pol.p,(double3*)direction,(double3*)w.ap.p);
        }
        dot(w,dim,direction,w.ap.p,&s->pap);
        molecular_pcg::update<<<blocks,threads>>>(dim,s,direction,w.ap.p,w.mu.p,w.residual.p);
        products();
        molecular_pcg::finish<false><<<1,threads>>>(blocks,pc.partial.p,s,tolerance);
        molecular_pcg::direction<<<blocks,threads>>>(dim,s,pc.z.p,direction);
    }
    matvec(w,n,self,w.mu.p);
    init_residual<<<blocks,threads>>>(dim,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p);
    dot(w,dim,w.residual.p,w.residual.p,h.norms.p+1);
    selectGuess<<<blocks,threads>>>(dim,h.oldMu.p,h.oldR.p,h.norms.p,w.mu.p,w.residual.p);
    check(cudaGetLastError(),"predict water induction correction");
    if(esp) ++pathStats.esp;else ++pathStats.mixed;
}
