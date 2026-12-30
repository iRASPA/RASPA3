// Standalone FP64 UFF host evaluator. Build with nvcc -std=c++17 --fmad=false.
// Distances in angstrom, energy in kcal/mol. All pointers in the C ABI are host pointers.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

namespace {
constexpr int threads = 128, maxBlocks = 512;

struct Vec {
  double x, y, z;
  __device__ double dot(Vec v) const { return x*v.x + y*v.y + z*v.z; }
  __device__ Vec cross(Vec v) const {
    return {y*v.z-z*v.y, z*v.x-x*v.z, x*v.y-y*v.x};
  }
  __device__ Vec unit() const {
    double s = 1.0 / sqrt(dot(*this));
    return {x*s,y*s,z*s};
  }
};

struct Host {
  const double *xyz, *sig, *eps;
  const unsigned char *skip;
  const int *ids;
  const double *coeff;
  double ax, by, cz, bx, cx, cy;
  int n, target;

  // The caller supplies X-aligned lattice columns (ax,0,0), (bx,by,0), (cx,cy,cz).
  __device__ Vec diff(int i, int j) const {
    const double *p = xyz + 3ull*i, *q = xyz + 3ull*j;
    Vec v{p[0]-q[0],p[1]-q[1],p[2]-q[2]};
    double nc = nearbyint(v.z/cz);
    v.z -= nc*cz;
    if (cx!=0. || cy!=0.) {
      v.y -= nc*cy;
      v.x -= nc*cx;
    }
    double nb = nearbyint(v.y/by);
    v.y -= nb*by;
    v.x -= nb*bx;
    v.x -= ax*nearbyint(v.x/ax);
    return v;
  }

  __device__ double bonded(size_t t) const {
    const int *id = ids + 5*t;
    int kind=id[0], i=id[1], j=id[2], k=id[3], l=id[4];
    if (target>=0 && i!=target && j!=target && k!=target && l!=target) return 0.;
    double K=coeff[2*t], p=coeff[2*t+1];
    Vec b=diff(i,j);
    if (kind==1) {
      double dr=sqrt(b.dot(b))-p;
      return K*dr*dr;
    }
    if (kind==5) {
      Vec normal=diff(k,i).cross(diff(l,i)).unit();
      double s=b.unit().dot(normal);
      double r=1.-s*s;
      return K*(1.-sqrt(r<0. ? 0. : r));
    }
    Vec d=diff(k,j);
    if (kind==4) {
      double z=b.cross(d).unit().dot(d.cross(diff(l,k)).unit());
      return K*(1.+p*(2.*z*z-1.));
    }
    double z=b.dot(d)/sqrt(b.dot(b)*d.dot(d));
    return kind==3 ? K*(z-p)*(z-p) : K*(1.-z*(4.*z*z-3.));
  }

  __device__ double pair(int i, int j) const {
    if (i==j || skip[size_t(i)*n+j]) return 0.;
    Vec v=diff(i,j);
    double rr=v.dot(v);
    if (rr>=100.) return 0.;
    double s=sqrt(sig[i]*sig[j]), e=sqrt(eps[i]*eps[j]);
    double y=s*s/rr;
    y*=y*y;
    return 4.*e*y*(y-1.);
  }
};

__device__ double warpSum(double x) {
  for (int offset=16; offset; offset/=2) x+=__shfl_down_sync(0xffffffffu,x,offset);
  return x;
}

// Fixed traversal and reduction order, without floating-point atomics.
__global__ void partialEnergies(Host host, size_t nt, size_t pairs, double *out) {
  const size_t start=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  const size_t step=size_t(gridDim.x)*blockDim.x;
  double sum=0.;
  for (size_t t=start;t<nt;t+=step) sum+=host.bonded(t);
  if (host.target>=0) {
    for (size_t j=start;j<pairs;j+=step) sum+=host.pair(host.target,int(j));
  } else {
    for (size_t idx=start;idx<pairs;idx+=step) {
      int i=int(idx/host.n), j=int(idx%host.n);
      if (j<i) sum+=host.pair(i,j);
    }
  }
  __shared__ double warp[threads/32];
  int lane=threadIdx.x%32, w=threadIdx.x/32;
  sum=warpSum(sum);
  if (lane==0) warp[w]=sum;
  __syncthreads();
  if (w==0) {
    double total=warpSum(lane<threads/32 ? warp[lane] : 0.);
    if (lane==0) out[blockIdx.x]=total;
  }
}

void check(cudaError_t status) {
  if (status!=cudaSuccess) throw status;
}

template<class T> struct Buffer {
  T *ptr=nullptr;
  size_t capacity=0;
  std::vector<T> mirror;

  void reserve(size_t count) {
    if (count<=capacity) return;
    mirror.clear();
    if (ptr) check(cudaFree(ptr));
    ptr=nullptr;
    capacity=0;
    check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)));
    capacity=count;
  }
  // What is on the device after an upload is no longer what the mirror holds: the mirror is emptied, so that
  // an 'update' that follows does not take the device for unchanged by a mirror of what was there before (a
  // call with a topology id, which uploads, between two calls without one, which update).
  void upload(const T *src, size_t count) {
    if (!count) return;
    mirror.clear();
    reserve(count);
    check(cudaMemcpy(ptr,src,count*sizeof(T),cudaMemcpyHostToDevice));
  }
  bool matches(const T *src, size_t count) const {
    return mirror.size()==count && (!count || !std::memcmp(src,mirror.data(),count*sizeof(T)));
  }
  // Compare values, never pointer identity. Callers may reuse buffers in place.
  void update(const T *src, size_t count) {
    if (matches(src,count)) return;
    mirror.clear();
    upload(src,count);
    if (count) mirror.assign(src,src+count);
  }
};

inline bool validBox6(const double* box) {
  if (!box) return false;
  for (int k=0;k<3;k++) if (!(box[k]>0.) || !std::isfinite(box[k])) return false;
  for (int k=3;k<6;k++) if (!std::isfinite(box[k])) return false;
  return true;
}

struct Scratch {
  int device;
  std::uint64_t topologyId=0;
  size_t cachedN=0,cachedT=0;
  Buffer<double> xyz,sig,eps,coeff,partials;
  Buffer<int> ids;
  Buffer<unsigned char> skip;
  explicit Scratch(int id):device(id) {}
  ~Scratch() {
    int old;
    if (cudaGetDevice(&old)!=cudaSuccess) return;
    if (old!=device && cudaSetDevice(device)!=cudaSuccess) return;
    for (void *p : {static_cast<void*>(xyz.ptr),static_cast<void*>(sig.ptr),
                    static_cast<void*>(eps.ptr),static_cast<void*>(coeff.ptr),
                    static_cast<void*>(partials.ptr),static_cast<void*>(ids.ptr),
                    static_cast<void*>(skip.ptr)}) if (p) cudaFree(p);
    if (old!=device) cudaSetDevice(old);
  }
};
} // namespace

// Returns cudaSuccess (zero) only after a completed, finite energy calculation.
extern "C" int raspa_uff_gpu_energy(std::uint64_t topology_id,int n,const double* xyz,const double* sig,
    const double* eps,const unsigned char* skip,int nt,const int* ids,
    const double* coeff,const double* box,int target,double* energy) noexcept {
  if (n<=0 || nt<0 || target < -1 || target>=n || !xyz || !sig || !eps || !skip ||
      (nt && (!ids || !coeff)) || !validBox6(box) || !energy) return cudaErrorInvalidValue;
  thread_local std::unique_ptr<Scratch> cache;
  try {
    int device;
    check(cudaGetDevice(&device));
    if (!cache || cache->device!=device) cache=std::make_unique<Scratch>(device);
    Scratch &s=*cache;
    const size_t N=n,T=nt;
    if (topology_id==0 || s.topologyId!=topology_id || s.cachedN!=N || s.cachedT!=T) {
      for (size_t t=0;t<T;t++) {
        const int *id=ids+5*t;
        if (id[0]<1 || id[0]>5) return cudaErrorInvalidValue;
        int arity=id[0]==1 ? 2 : id[0]<=3 ? 3 : 4;
        for (int k=1;k<=arity;k++) if (id[k]<0 || id[k]>=n) return cudaErrorInvalidValue;
        for (int k=arity+1;k<=4;k++) if (id[k]!=-1) return cudaErrorInvalidValue;
      }
      if (topology_id!=0) {
        s.ids.upload(ids,5*T);
        s.sig.upload(sig,N);
        s.eps.upload(eps,N);
        s.coeff.upload(coeff,2*T);
        s.skip.upload(skip,N*N);
      } else {
        s.ids.update(ids,5*T);
        s.sig.update(sig,N);
        s.eps.update(eps,N);
        s.coeff.update(coeff,2*T);
        s.skip.update(skip,N*N);
      }
      s.topologyId=topology_id;
      s.cachedN=N;
      s.cachedT=T;
    }
    s.xyz.upload(xyz,3*N);
    size_t pairs=target<0 ? N*N : N;
    int blocks=int(std::min<size_t>(maxBlocks,(std::max(T,pairs)+threads-1)/threads));
    s.partials.reserve(blocks);
    Host host{s.xyz.ptr,s.sig.ptr,s.eps.ptr,s.skip.ptr,s.ids.ptr,s.coeff.ptr,
              box[0],box[1],box[2],box[3],box[4],box[5],n,target};
    partialEnergies<<<blocks,threads>>>(host,T,pairs,s.partials.ptr);
    check(cudaGetLastError());
    double partial[maxBlocks];
    check(cudaMemcpy(partial,s.partials.ptr,blocks*sizeof(double),cudaMemcpyDeviceToHost));
    double total=0.;
    for (int k=0;k<blocks;k++) total+=partial[k];
    if (!std::isfinite(total)) return cudaErrorInvalidValue;
    *energy=total;
    return cudaSuccess;
  } catch (cudaError_t status) {
    cache.reset();
    return status;
  } catch (...) {
    cache.reset();
    return cudaErrorMemoryAllocation;
  }
}

#include "uff_md_forces.cuh"

// Deterministic proposal forces only. The Metropolis endpoint uses full MBX.
namespace {
// JointBodies guide-only layout (p0,p1,p2,type,p3,p4) in RASPA internal units.
// Keep this separate from the four-column endpoint table below.
constexpr int guidePairStride = 6;
__global__ void rigidKickKernel(Host h,int nh,int ns,int n,const int* t,const double* q,
                               const double* pair,int nt,double el,double* out) {
  const int w=threadIdx.x/32,b=(blockDim.x/32)*blockIdx.x+w;
  if(b>=n)return;
  double x=0.,y=0.,z=0.;
  for(int j=(b<nh?nh:0)+threadIdx.x%32;j<n;j+=32) {
    if(b>=nh && j>=nh && (b-nh)/ns==(j-nh)/ns)continue;
    const auto r=h.diff(b,j);
    const double r2=r.dot(r);
    const bool gg=(j>=nh && b>=nh);
    if(r2>=(gg?196.:100.))continue;
    const double *a=pair+guidePairStride*(t[b]*nt+t[j]);
    const double ri=1./sqrt(r2);
    double c=0.;
    if(a[3]==3.) {
      const double v=exp(a[1]*(a[2]-r2*ri));
      c=2.*a[0]*a[1]*v*(v-1.)*ri;
    } else if(a[3]==1.) {
      const double s=a[1]*a[1]/r2, r6=s*s*s;
      c=24.*a[0]*r6*(2.*r6-1.)/r2;
    } else if(a[3]==8. || a[3]==15.) {
      // c = -U'(r)/r. For hydrated-ion-water, p4 < 0 gives a repulsive core.
      const double inv2=1./r2,inv4=inv2*inv2,inv6=inv4*inv2;
      if(a[3]==8.)
        c=(12.*a[0]*inv6-6.*a[1])*inv6*inv2;
      else
        c=a[0]*a[1]*exp(-a[1]*(r2*ri))*ri -
          (4.*a[2]*inv4+6.*a[4]*inv6+12.*a[5]*inv6*inv6)*inv2;
    }
    const double ar=.24*r2*ri;
    c+=el*q[b]*q[j]*(erfc(ar)+1.1283791670955126*ar*exp(-ar*ar))*ri/r2;
    x+=c*r.x;y+=c*r.y;z+=c*r.z;
  }
  x=warpSum(x);y=warpSum(y);z=warpSum(z);
  if(threadIdx.x%32==0){out[3*b]=x;out[3*b+1]=y;out[3*b+2]=z;}
}
}
extern "C" int raspa_guest_kick_radial6(int nh,int ns,int n,const double* xyz,const int* t,const double* q,
 const double* pair,int nt,double el,const double* box,double* out) noexcept {
 if(n<nh||nh<=0||ns<1||ns>32||(n-nh)%ns!=0||nt<=0||nt>256||!validBox6(box))return cudaErrorInvalidValue;
 thread_local std::unique_ptr<Scratch> joint;
 try{
   int device;check(cudaGetDevice(&device));
   if(!joint || joint->device!=device)joint=std::make_unique<Scratch>(device);
   auto& s=*joint;s.xyz.upload(xyz,3ull*n);s.sig.update(q,n);s.coeff.update(pair,guidePairStride*nt*nt);
   s.ids.update(t,n);s.partials.reserve(3ull*n);
   Host h{s.xyz.ptr,nullptr,nullptr,nullptr,nullptr,nullptr,box[0],box[1],box[2],box[3],box[4],box[5],n,-1};
   rigidKickKernel<<<(n+3)/4,128>>>(h,nh,ns,n,s.ids.ptr,s.sig.ptr,s.coeff.ptr,nt,el,s.partials.ptr);
   check(cudaGetLastError());
   check(cudaMemcpy(out,s.partials.ptr,3ull*n*sizeof(double),cudaMemcpyDeviceToHost));
   for(int i=0;i<3*n;i++)if(!std::isfinite(out[i]))return cudaErrorInvalidValue;
   return cudaSuccess;
 }catch(cudaError_t e){return e;}catch(...){return cudaErrorMemoryAllocation;}
}

#ifndef UFF_FORCE_HOST_CHECK
// CUDA-resident guide integration for joint HMC. The packed state has host and
// guest atoms, host velocities, then 13 doubles per rigid molecule (R,v,w,q).
// The first and last transfers include no force arrays in production.
namespace {
namespace joint_vv {
using uff_motion::plusV;
using uff_motion::minusV;
using uff_motion::timesV;
__device__ inline Vec read3(const double* x){return {x[0],x[1],x[2]};}
__device__ inline void write3(double* x, Vec r){x[0]=r.x;x[1]=r.y;x[2]=r.z;}

__device__ inline void rotateGuest(double* xyz,double* state,const double* ref,int ns,
                                   Vec com,Vec v,Vec w,double dt){
  const Vec next=plusV(com,timesV(v,dt));
  double* q=state+9;
  double qx=q[0],qy=q[1],qz=q[2],qr=q[3];
  if(ns>1){
    const double norm2=w.dot(w),len=sqrt(norm2);
    double s=0.,c=1.;
    Vec u{0.,0.,0.};
    if(norm2!=0.){
      const double half=.5*(dt*len);
      s=sin(half);c=cos(half);
      u={s*(w.x/len),s*(w.y/len),s*(w.z/len)};
    }
    // Left multiplication by the lab-frame incremental quaternion.
    const Vec a{qx,qy,qz};const double r=qr;
    const double b=c*r-u.x*a.x-u.y*a.y-u.z*a.z;
    const double x=c*a.x+u.x*r+u.y*a.z-u.z*a.y;
    const double y=c*a.y-u.x*a.z+u.y*r+u.z*a.x;
    const double z=c*a.z+u.x*a.y-u.y*a.x+u.z*r;
    const double l=sqrt(b*b+x*x+y*y+z*z);
    if(l!=0.){qx=x/l;qy=y/l;qz=z/l;qr=b/l;}
    q[0]=qx;q[1]=qy;q[2]=qz;q[3]=qr;
  }
  write3(state,next);
  // Exact reconstruction from body-frame reference coordinates eliminates rigid-body drift.
  const Vec uq{qx,qy,qz};
  for(int j=0;j<ns;j++){
    double* p=xyz+3*j;
    const Vec t=read3(ref+3*j);
    const Vec t1=timesV(uq,2.*uq.dot(t)),t2=timesV(t,qr*qr-uq.dot(uq)),t3=timesV(uq.cross(t),2.*qr);
    write3(p,plusV(next,plusV(plusV(t1,t2),t3)));
  }
}

// One thread per host atom or rigid molecule. Each force snapshot is read-only.
// At intermediate positions use two half kicks to keep rounding consistent.
__global__ void advance(double* state,int nh,int ns,int ng,const double* masses,
                        double mass,double inertia,double conv,double dt,
                        const double* uf,const double* pair,const double* ref,
                        const double* nRefXyz,int* nDirty,double triggerDisp2,
                        int kicks,bool drift){
  const int i=int(blockIdx.x)*int(blockDim.x)+int(threadIdx.x);
  if(i>=nh+ng)return;
  double* vh=state+3*(nh+ns*ng);
  if(i<nh){
    for(int j=3*i;j<3*i+3;j++){
      const double a=(.5*dt)*(uf[j]+pair[j]*conv)/(conv*masses[i]);
      for(int k=0;k<kicks;++k)vh[j]+=a;
      if(drift)state[j]+=dt*vh[j];
    }
    if(drift && nRefXyz && nDirty && *nDirty==0){
      const double dx=state[3*i]-nRefXyz[3*i];
      const double dy=state[3*i+1]-nRefXyz[3*i+1];
      const double dz=state[3*i+2]-nRefXyz[3*i+2];
      if(dx*dx+dy*dy+dz*dz>=triggerDisp2)atomicOr(nDirty,1);
    }
    return;
  }
  const int idx=i-nh;
  const int offset=3*(nh+ns*idx);
  double* body=vh+3*nh+13*idx;
  Vec f{0.,0.,0.},tau{0.,0.,0.};
  const Vec com=read3(body);
  Vec v=read3(body+3),w=read3(body+6);
  for(int j=0;j<ns;++j){
    const int a=offset+3*j;
    const Vec fi=read3(pair+a);
    f=plusV(f,fi);
    tau=plusV(tau,minusV(read3(state+a),com).cross(fi));
  }
  for(int k=0;k<kicks;++k){
    v=plusV(v,timesV(f,(.5*dt)/mass));
    if(ns>1)w=plusV(w,timesV(tau,(.5*dt)/inertia));
  }
  write3(body+3,v);write3(body+6,w);
  if(drift)rotateGuest(state+offset,body,ref,ns,com,v,w,dt);
}
struct Buffers {
  uff_motion::ForceScratch uff;
  Scratch g;
  explicit Buffers(int d):uff(d),g(d){}
};
} // namespace joint_vv
}

extern "C" int raspa_uff_joint_verlet_radial6(
    std::uint64_t topology_id,int nh,int ns,int ng,int nstep,double dt,double conv,double mg,double inertia,
    const double* mass,const double* sigma,const double* eps,const unsigned char* skip,
    int terms,const int* ids,const double* coeff,const double* box,const double* ref,
    int nt,const int* typ,const double* charge,const double* pair,double el,
    double* state,double* probeUFF,double* probePair) noexcept {
  if(nh<1||nh>16384||ns<1||ns>32||ng<0||ng>1000000||terms<0||terms>256*nh||nt<1||nt>256||
     nstep<1||nstep>256||!(dt>0.)||!(conv>0.)||!(mg>0.)||!(inertia>0.)||
     !mass||!sigma||!eps||!skip||(terms&&(!ids||!coeff))||!validBox6(box)||!ref||!typ||!charge||
     !pair||!state)return cudaErrorInvalidValue;
  const int n=nh+ns*ng;
  const size_t count=3ull*n+3ull*nh+13ull*ng;
  thread_local std::unique_ptr<joint_vv::Buffers> cache;
  try {
    int device;check(cudaGetDevice(&device));
    if(!cache||cache->uff.device!=device)cache=std::make_unique<joint_vv::Buffers>(device);
    auto& u=cache->uff;auto& g=cache->g;
    if(!u.prepareStatic(topology_id,nh,terms,ids,sigma,eps,skip,coeff,mass))return cudaErrorInvalidValue;
    g.ids.update(typ,n);g.sig.update(charge,n);g.coeff.update(pair,guidePairStride*nt*nt);
    g.eps.update(ref,3ull*ns);
    g.partials.reserve(3ull*n);
    u.xyz.upload(state,count);
    Host host{u.xyz.ptr,u.sig.ptr,u.eps.ptr,u.skip.ptr,u.ids.ptr,u.coeff.ptr,
              box[0],box[1],box[2],box[3],box[4],box[5],nh,-1};
    u.prepareVerlet(host,box);
    Host all{u.xyz.ptr,nullptr,nullptr,nullptr,nullptr,nullptr,box[0],box[1],box[2],box[3],box[4],box[5],n,-1};
    for(int step=0;step<=nstep;++step){
      if(terms){
        uff_motion::bondedKernel<<<(terms+threads-1)/threads,threads>>>(host,terms,u.endpoint.ptr);
        check(cudaGetLastError());
      }
      const int per=threads/32;
      uff_motion::gatherKernel<<<(nh+per-1)/per,threads>>>(
          host,u.endpoint.ptr,u.offset.ptr,u.incidence.ptr,
          u.verletActive?u.nDirty.ptr:nullptr,u.nCount.ptr,u.nList.ptr,u.force.ptr);
      check(cudaGetLastError());
      rigidKickKernel<<<(n+per-1)/per,threads>>>(all,nh,ns,n,g.ids.ptr,g.sig.ptr,g.coeff.ptr,nt,el,g.partials.ptr);
      check(cudaGetLastError());
      joint_vv::advance<<<(nh+ng+threads-1)/threads,threads>>>(
          u.xyz.ptr,nh,ns,ng,u.partials.ptr,mg,inertia,conv,dt,u.force.ptr,g.partials.ptr,g.eps.ptr,
          u.verletActive?u.nRefXyz.ptr:nullptr,u.verletActive?u.nDirty.ptr:nullptr,u.triggerDisp2,
          step>0 && step<nstep ? 2 : 1,step<nstep);
      check(cudaGetLastError());
    }
    check(cudaMemcpy(state,u.xyz.ptr,count*sizeof(double),cudaMemcpyDeviceToHost));
    if(probeUFF)check(cudaMemcpy(probeUFF,u.force.ptr,3ull*nh*sizeof(double),cudaMemcpyDeviceToHost));
    if(probePair)check(cudaMemcpy(probePair,g.partials.ptr,3ull*n*sizeof(double),cudaMemcpyDeviceToHost));
    for(size_t i=0;i<count;++i)if(!std::isfinite(state[i]))return cudaErrorInvalidValue;
    return cudaSuccess;
  }catch(cudaError_t e){cache.reset();return e;}
   catch(...){cache.reset();return cudaErrorMemoryAllocation;}
}
#endif


// Appended to uff_host_gpu.cu, compile --fmad=false, no --use_fast_math.
// This endpoint is the unshifted, fully coupled framework--guest VDW sum only.
// All energies including the single-pair overlap limit are in RASPA units.
// The host must check zero shifts, no grid, unit scaling, 10 A cutoff and a
// nonrectangular cell. Charge, tail and guest--guest terms stay with the caller.
namespace {
namespace hg_endpoint {
struct Cell { double v[18]; };
__device__ inline Vec mul(const double* a,Vec v){
  return {a[0]*v.x+a[3]*v.y+a[6]*v.z,
          a[1]*v.x+a[4]*v.y+a[7]*v.z,
          a[2]*v.x+a[5]*v.y+a[8]*v.z};
}
__device__ inline double wrap(double x){
  // SimulationBox::applyPeriodicBoundaryConditions, nonrectangular branch.
  // Same signed truncation at fractional half-cell ties, not nearbyint.
  return x-trunc(x+(x>=0. ? .5 : -.5));
}
__global__ void eval(int nh,const double* xyz,const int* typ,const double* pair,
                     int nt,double limit,Cell cell,double* out){
  const int j=nh+int(blockIdx.x),tid=int(threadIdx.x);
  const double* g=xyz+3ull*j;
  const double* row=pair+4ull*typ[j]*nt;
  double sum=0.;
  unsigned int status=0;
  for(int i=tid;i<nh;i+=threads){
    const double* h=xyz+3ull*i;
    const Vec s=mul(cell.v+9,Vec{g[0]-h[0],g[1]-h[1],g[2]-h[2]});
    const Vec d=mul(cell.v,Vec{wrap(s.x),wrap(s.y),wrap(s.z)});
    const double r2=d.dot(d);
    // Rounding of CPU matrix-vector products can flip strict cutoff tests.
    // With face widths >20 A, fractional ties cannot affect a pair in range.
    if(!isfinite(r2) || fabs(r2-100.)<=1.e-10)status|=2u;
    if(!(r2<100.))continue;
    const double rr=fmax(r2,1.e-20);
    const double* p=row+4ull*typ[i];
    double e=0.;
    if(p[3]==1.){ // potentials/pair_vdw.ixx, full-coupling order
      const double inv=1./rr,s2=p[1]*p[1];
      const double t=(s2*s2*s2)*(inv*inv*inv);
      e=(4.*p[0])*(t*(t-1.));
    }else if(p[3]==3.){ // potentials/vdw_rare_derivatives.ixx
      const double a=1.-exp(-p[1]*(sqrt(rr)-p[2]));
      e=p[0]*(a*a-1.);
    }
    if(e>limit)status|=1u;
    if(fabs(e-limit)<=1.e-12*fmax(1.,fabs(limit)))status|=2u;
    sum+=e;
  }
  // One deterministic partial per guest atom. No floating point atomics.
  const int lane=tid%32,w=tid/32;
  __shared__ double sums[threads/32];
  __shared__ unsigned int masks[threads/32];
  sum=warpSum(sum);
  for(int d=16;d;d/=2)status|=__shfl_down_sync(0xffffffffu,status,d);
  if(!lane){sums[w]=sum;masks[w]=status;}
  __syncthreads();
  if(!w){
    sum=warpSum(lane<threads/32?sums[lane]:0.);
    status=lane<threads/32?masks[lane]:0u;
    for(int d=16;d;d/=2)status|=__shfl_down_sync(0xffffffffu,status,d);
    if(!lane){out[2*blockIdx.x]=sum;out[2*blockIdx.x+1]=double(status);}
  }
}
} // namespace hg_endpoint
} // namespace

// n counts all atoms, with nh host atoms first. pair is a full [nt][nt][4]
// endpoint table (x,y,z,type). box holds cell then inverseCell,
// each in column order ax,ay,az,bx,by,bz,cx,cy,cz. Only use outputs on rc=0.
// rc=-1 means unsupported input, -2 means redo on CPU at a numeric boundary.
extern "C" int raspa_uff_hg_endpoint(int nh,int n,const double* xyz,const int* typ,
    const double* pair,int nt,double overlap,const double* box,double* energy,int* rejected) noexcept {
  if(nh<0 || n<nh || n>1048576 || nt<1 || nt>256 || !xyz || !typ || !pair ||
     !box || !energy || !rejected || !std::isfinite(overlap))return -1;
  if(nh==0 || n==nh){*energy=0.;*rejected=0;return 0;}
  bool h[256]{},g[256]{};
  for(int i=0;i<n;++i){
    if(typ[i]<0 || typ[i]>=nt)return -1;
    (i<nh?h:g)[typ[i]]=true;
  }
  for(int j=0;j<nt;++j)if(g[j])for(int i=0;i<nt;++i)if(h[i]){
    const double kind=pair[4ull*(j*nt+i)+3];
    if(kind!=0. && kind!=1. && kind!=3.)return -1;
  }
  hg_endpoint::Cell cell{};
  for(int k=0;k<18;++k){
    if(!std::isfinite(box[k]))return -1;
    cell.v[k]=box[k];
  }
  for(int k=9;k<12;++k){
    const double norm2=box[k]*box[k]+box[k+3]*box[k+3]+box[k+6]*box[k+6];
    if(!(norm2>0. && norm2<.0025))return -1;
  }
  thread_local std::unique_ptr<Scratch> cache;
  thread_local std::vector<double> partial;
  try{
    int device;
    check(cudaGetDevice(&device));
    if(!cache || cache->device!=device)cache=std::make_unique<Scratch>(device);
    auto& s=*cache;
    s.ids.update(typ,n);
    s.coeff.update(pair,4ull*nt*nt);
    s.xyz.upload(xyz,3ull*n);
    partial.resize(2ull*(n-nh));
    s.partials.reserve(partial.size());
    hg_endpoint::eval<<<n-nh,threads>>>(nh,s.xyz.ptr,s.ids.ptr,s.coeff.ptr,nt,overlap,cell,s.partials.ptr);
    check(cudaGetLastError());
    check(cudaMemcpy(partial.data(),s.partials.ptr,partial.size()*sizeof(double),cudaMemcpyDeviceToHost));
    double sum=0.;
    int flags=0;
    for(size_t i=0;i<partial.size();i+=2){
      sum+=partial[i];
      flags|=static_cast<int>(partial[i+1]);
    }
    if((flags&2) || !std::isfinite(sum))return -2;
    *energy=sum;
    *rejected=flags&1;
    return 0;
  }catch(cudaError_t err){cache.reset();return err;}
   catch(...){cache.reset();return cudaErrorMemoryAllocation;}
}

