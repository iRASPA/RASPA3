// Included at the end of uff_host_gpu.cu. Units are kcal/mol/angstrom.
// Differentiate the same UFF model used for the endpoint energy, including
// its minimum image convention and exclusions. No atomics: one fixed slot
// per term endpoint, followed by a fixed-order gather for each atom.
#pragma once
namespace {
namespace uff_motion {
__device__ inline Vec plusV(Vec a, Vec b) {return {a.x+b.x,a.y+b.y,a.z+b.z};}
__device__ inline Vec timesV(Vec v, double s) {return {v.x*s,v.y*s,v.z*s};}
__device__ inline Vec minusV(Vec a, Vec b) {return {a.x-b.x,a.y-b.y,a.z-b.z};}

// Chain rule through unit vectors. ga and gb are gradients, not forces.
__device__ inline void cosineGrad(Vec a, Vec b, double z, double prefactor,
                                  Vec& ga, Vec& gb) {
  const double ia=1./sqrt(a.dot(a)), ib=1./sqrt(b.dot(b));
  const Vec ah=timesV(a,ia), bh=timesV(b,ib);
  ga=timesV(minusV(bh,timesV(ah,z)),prefactor*ia);
  gb=timesV(minusV(ah,timesV(bh,z)),prefactor*ib);
}
__device__ inline void bondedForce(const Host& h, int t, Vec* f) {
  const int* id=h.ids+size_t(t)*5;
  const int kind=id[0],i=id[1],j=id[2],k=id[3],l=id[4];
  const double K=h.coeff[2*t],q=h.coeff[2*t+1];
  const Vec b=h.diff(i,j);
  if(kind==1){
    const double r=sqrt(b.dot(b));
    f[0]=timesV(b,-2.*K*(r-q)/r);
    f[1]=timesV(f[0],-1.);
    return;
  }
  if(kind==5){
    const Vec v=h.diff(k,i),u=h.diff(l,i),normal=v.cross(u);
    const double z=b.unit().dot(normal.unit());
    const double r=1.-z*z;
    // At the exact cusp choose the symmetric zero subgradient. This only
    // defines the proposal, never the acceptance energy.
    const double prefactor=r>0.?K*z/sqrt(r):0.;
    Vec gb,gn;
    cosineGrad(b,normal,z,prefactor,gb,gn);
    const Vec gv=u.cross(gn),gu=gn.cross(v);
    f[0]=minusV(plusV(gv,gu),gb);
    f[1]=gb;
    f[2]=timesV(gv,-1.);
    f[3]=timesV(gu,-1.);
    return;
  }
  const Vec d=h.diff(k,j);
  if(kind==4){
    const Vec e=h.diff(l,k),normal=b.cross(d),second=d.cross(e);
    const double z=normal.unit().dot(second.unit());
    Vec gn,gs;
    cosineGrad(normal,second,z,4.*K*q*z,gn,gs);
    const Vec gb=d.cross(gn),gd=plusV(gn.cross(b),e.cross(gs)),ge=gs.cross(d);
    f[0]=timesV(gb,-1.);
    f[1]=plusV(gb,gd);
    f[2]=minusV(ge,gd);
    f[3]=timesV(ge,-1.);
    return;
  }
  const double z=b.dot(d)/sqrt(b.dot(b)*d.dot(d));
  const double prefactor=(kind==3)?2.*K*(z-q):3.*K*(1.-4.*z*z);
  Vec gb,gd;
  cosineGrad(b,d,z,prefactor,gb,gd);
  f[0]=timesV(gb,-1.);
  f[1]=plusV(gb,gd);
  f[2]=timesV(gd,-1.);
}
static constexpr int maxVerletNeighbors = 1024;
__device__ inline Vec pairForceUnchecked(const Host& h,int i,int j) {
  const Vec v=h.diff(i,j);
  const double rr=v.dot(v);
  if(rr>=100.) return {0.,0.,0.};
  const double s=sqrt(h.sig[i]*h.sig[j]);
  double y=s*s/rr;
  y*=y*y;
  return timesV(v,24.*sqrt(h.eps[i]*h.eps[j])*y*(2.*y-1.)/rr);
}
__device__ inline Vec pairForce(const Host& h,int i,int j) {
  if(i==j || h.skip[size_t(i)*h.n+j]) return {0.,0.,0.};
  return pairForceUnchecked(h,i,j);
}

#ifndef UFF_FORCE_HOST_CHECK
__global__ void bondedKernel(Host h,int nt,Vec* endpoint) {
  const int t=blockIdx.x*blockDim.x+threadIdx.x;
  if(t<nt) bondedForce(h,t,endpoint+size_t(4)*t);
}
__global__ void buildVerletKernel(Host h,double listR2,double* refXyz,int* nCount,int* nList,int* dirty) {
  const int lane=threadIdx.x%32;
  const int i=(blockIdx.x*blockDim.x+threadIdx.x)/32;
  if(i>=h.n)return;
  if(lane<3)refXyz[3*i+lane]=h.xyz[3*i+lane];
  int* row=nList+size_t(i)*maxVerletNeighbors;
  int count=0;
  for(int base=0;base<h.n;base+=32){
    const int j=base+lane;
    bool keep=false;
    if(j<h.n && j!=i && !h.skip[size_t(i)*h.n+j]){
      const Vec v=h.diff(i,j);
      keep=(v.dot(v)<listR2);
    }
    const unsigned int mask=__ballot_sync(0xffffffffu,keep);
    const int add=__popc(mask);
    if(count+add>maxVerletNeighbors){
      if(!lane)atomicOr(dirty,2);
      return;
    }
    if(keep){
      const int rank=__popc(mask&((1u<<lane)-1u));
      row[count+rank]=j;
    }
    count+=add;
  }
  if(!lane)nCount[i]=count;
}
__global__ void checkVerletSkinKernel(const double* xyz,const double* refXyz,int nh,double triggerDisp2,int* dirty) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=nh)return;
  const double dx=xyz[3*i]-refXyz[3*i];
  const double dy=xyz[3*i+1]-refXyz[3*i+1];
  const double dz=xyz[3*i+2]-refXyz[3*i+2];
  if(dx*dx+dy*dy+dz*dz>=triggerDisp2)atomicOr(dirty,1);
}
__global__ void gatherKernel(Host h,const Vec* endpoint,const int* offset,const int* incidence,
                             const int* dirty,const int* nCount,const int* nList,double* force) {
  const int lane=threadIdx.x%32;
  const int i=(blockIdx.x*blockDim.x+threadIdx.x)/32;
  if(i>=h.n)return; // uniform within each warp
  Vec f{0.,0.,0.};
  for(int k=offset[i]+lane;k<offset[i+1];k+=32)f=plusV(f,endpoint[incidence[k]]);
  if(dirty && *dirty==0){
    const int cnt=nCount[i];
    const int* row=nList+size_t(i)*maxVerletNeighbors;
    for(int k=lane;k<cnt;k+=32)f=plusV(f,pairForceUnchecked(h,i,row[k]));
  }else{
    for(int j=lane;j<h.n;j+=32)f=plusV(f,pairForce(h,i,j));
  }
  f.x=warpSum(f.x); f.y=warpSum(f.y); f.z=warpSum(f.z);
  if(!lane){force[3*i]=f.x;force[3*i+1]=f.y;force[3*i+2]=f.z;}
}

struct ForceScratch: Scratch {
  bool hasMass=false,verletReady=false,verletOverflow=false,verletActive=false;
  double cachedBox[6]{};
  double listRadius2=0.,triggerDisp2=0.;
  Buffer<Vec> endpoint;
  Buffer<int> offset,incidence,nCount,nList,nDirty;
  Buffer<double> force,nRefXyz;
  explicit ForceScratch(int id):Scratch(id){}
  ~ForceScratch(){
    int old;
    if(cudaGetDevice(&old)!=cudaSuccess)return;
    if(old!=device && cudaSetDevice(device)!=cudaSuccess)return;
    for(void* p:{static_cast<void*>(endpoint.ptr),static_cast<void*>(offset.ptr),
                 static_cast<void*>(incidence.ptr),static_cast<void*>(nCount.ptr),
                 static_cast<void*>(nList.ptr),static_cast<void*>(nDirty.ptr),
                 static_cast<void*>(force.ptr),static_cast<void*>(nRefXyz.ptr)})
      if(p) cudaFree(p);
    if(old!=device) cudaSetDevice(old);
  }
  bool prepareStatic(std::uint64_t topId,int n,int nt,const int* id,const double* sigma,
                     const double* epsilon,const unsigned char* skipMat,const double* coeffArr,
                     const double* massArr=nullptr){
    if(topId!=0 && topologyId==topId && cachedN==size_t(n) && cachedT==size_t(nt)){
      if(massArr && !hasMass){
        partials.upload(massArr,n);
        hasMass=true;
      }
      return true;
    }
    std::vector<int> starts(n+1,0);
    for(int t=0;t<nt;t++){
      const int* row=id+size_t(t)*5;
      if(row[0]<1 || row[0]>5)return false;
      const int count=row[0]==1?2:(row[0]<=3?3:4);
      for(int k=1;k<=count;k++){
        if(row[k]<0||row[k]>=n)return false;
        ++starts[row[k]+1];
      }
      for(int k=count+1;k<=4;k++)if(row[k]!=-1)return false;
    }
    for(int i=1;i<=n;i++)starts[i]+=starts[i-1];
    std::vector<int> cursor=starts, list(starts.back());
    for(int t=0;t<nt;t++){
      const int* row=id+size_t(t)*5;
      for(int k=1;k<=4 && row[k]>=0;k++)list[cursor[row[k]]++]=4*t+k-1;
    }
    ids.upload(id,5ull*nt);
    offset.upload(starts.data(),starts.size());
    incidence.upload(list.data(),list.size());
    sig.upload(sigma,n);
    eps.upload(epsilon,n);
    skip.upload(skipMat,size_t(n)*n);
    coeff.upload(coeffArr,2ull*nt);
    if(massArr){
      partials.upload(massArr,n);
      hasMass=true;
    }else hasMass=false;
    endpoint.reserve(4ull*nt);
    force.reserve(3ull*n);
    topologyId=topId;
    cachedN=n;
    cachedT=nt;
    verletReady=false;
    verletOverflow=false;
    verletActive=false;
    return true;
  }
  void prepareVerlet(const Host& h,const double* box){
    for(int k=0;k<6;++k){
      if(cachedBox[k]!=box[k]){
        verletReady=false;
        verletOverflow=false;
        cachedBox[k]=box[k];
      }
    }
    const double rMax=0.5*std::min({box[0],box[1],box[2]});
    const double skin=std::min(2.0,0.9*(rMax-10.0));
    if(skin<0.2 || verletOverflow){
      verletActive=false;
      return;
    }
    const double listR=10.0+skin,trig=0.45*skin;
    listRadius2=listR*listR;
    triggerDisp2=trig*trig;
    nRefXyz.reserve(3ull*h.n);
    nCount.reserve(size_t(h.n));
    nList.reserve(size_t(h.n)*maxVerletNeighbors);
    nDirty.reserve(1);
    auto rebuild=[&](){
      const int zero=0;
      check(cudaMemcpy(nDirty.ptr,&zero,sizeof(int),cudaMemcpyHostToDevice));
      constexpr int per=threads/32;
      buildVerletKernel<<<(h.n+per-1)/per,threads>>>(h,listRadius2,nRefXyz.ptr,nCount.ptr,nList.ptr,nDirty.ptr);
      check(cudaGetLastError());
      int status=0;
      check(cudaMemcpy(&status,nDirty.ptr,sizeof(int),cudaMemcpyDeviceToHost));
      if(status&2){
        verletOverflow=true;
        verletReady=false;
        verletActive=false;
        return;
      }
      verletReady=true;
      verletActive=true;
    };
    if(!verletReady){
      rebuild();
      return;
    }
    checkVerletSkinKernel<<<(h.n+threads-1)/threads,threads>>>(h.xyz,nRefXyz.ptr,h.n,triggerDisp2,nDirty.ptr);
    check(cudaGetLastError());
    int status=0;
    check(cudaMemcpy(&status,nDirty.ptr,sizeof(int),cudaMemcpyDeviceToHost));
    if(status&2){
      verletOverflow=true;
      verletReady=false;
      verletActive=false;
      return;
    }
    if(status&1)rebuild();
    else verletActive=true;
  }
};
#endif
} // namespace uff_motion
} // namespace

#ifndef UFF_FORCE_HOST_CHECK
extern "C" int raspa_uff_gpu_force(std::uint64_t topology_id,int n,const double* xyz,const double* sigma,
  const double* epsilon,const unsigned char* skip,int num_terms,const int* ids,
  const double* coeff,const double* box,double* force) noexcept {
  if(n<=0 || n>16384 || num_terms<0 || num_terms>256*n || !xyz || !sigma ||
     !epsilon || !skip || (num_terms && (!ids || !coeff)) || !validBox6(box) || !force)
    return cudaErrorInvalidValue;
  thread_local std::unique_ptr<uff_motion::ForceScratch> cache;
  try{
    int device;
    check(cudaGetDevice(&device));
    if(!cache || cache->device!=device)cache=std::make_unique<uff_motion::ForceScratch>(device);
    auto& s=*cache;
    if(!s.prepareStatic(topology_id,n,num_terms,ids,sigma,epsilon,skip,coeff))return cudaErrorInvalidValue;
    s.xyz.upload(xyz,3ull*n);
    Host h{s.xyz.ptr,s.sig.ptr,s.eps.ptr,s.skip.ptr,s.ids.ptr,s.coeff.ptr,
           box[0],box[1],box[2],box[3],box[4],box[5],n,-1};
    s.prepareVerlet(h,box);
    if(num_terms){
      uff_motion::bondedKernel<<<(num_terms+threads-1)/threads,threads>>>(h,num_terms,s.endpoint.ptr);
      check(cudaGetLastError());
    }
    constexpr int atomsPerBlock=threads/32;
    uff_motion::gatherKernel<<<(n+atomsPerBlock-1)/atomsPerBlock,threads>>>(
      h,s.endpoint.ptr,s.offset.ptr,s.incidence.ptr,
      s.verletActive?s.nDirty.ptr:nullptr,s.nCount.ptr,s.nList.ptr,s.force.ptr);
    check(cudaGetLastError());
    check(cudaMemcpy(force,s.force.ptr,3ull*n*sizeof(double),cudaMemcpyDeviceToHost));
    for(int i=0;i<3*n;i++)if(!std::isfinite(force[i]))return cudaErrorInvalidValue;
    return cudaSuccess;
  }catch(cudaError_t err){
    cache.reset();
    return err;
  }catch(...){
    cache.reset();
    return cudaErrorMemoryAllocation;
  }
}
#endif
