#include "term_result_batch.cuh"
// GPU evaluation of keyed MB-pol water trimers. The polynomial and its 36 variables are generated from MBX.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <new>
#include <vector>
#include "water_trimer_model.cuh"

namespace raspa_term_returns { cudaStream_t shortRangeStream() noexcept; }

namespace water_trimer {
struct Cell { double box[9], inverse[9]; bool diagonal; };

__device__ inline double component(const double* matrix, const double* xyz, int axis) {
    return matrix[axis]*xyz[0] + matrix[axis+3]*xyz[1] + matrix[axis+6]*xyz[2];
}
template<class T> struct Buffer {
    T* p=nullptr;
    size_t capacity=0;
    bool reserve(size_t n,bool preserve=false,cudaStream_t stream=nullptr) {
        if(n<=capacity)return true;
        if(stream && p && cudaStreamSynchronize(stream)!=cudaSuccess)return false;
        size_t size=std::max(n,capacity+capacity/2);
        T* fresh=nullptr;
        if(cudaMalloc(reinterpret_cast<void**>(&fresh),sizeof(T)*size)!=cudaSuccess)return false;
        if(preserve && capacity){
            const cudaError_t rc=stream
                ? cudaMemcpyAsync(fresh,p,sizeof(T)*capacity,cudaMemcpyDeviceToDevice,stream)
                : cudaMemcpy(fresh,p,sizeof(T)*capacity,cudaMemcpyDeviceToDevice);
            if(rc!=cudaSuccess || (stream && cudaStreamSynchronize(stream)!=cudaSuccess)){
                cudaFree(fresh);return false;
            }
        }
        if(p)cudaFree(p);
        p=fresh;capacity=size;return true;
    }
    ~Buffer(){if(p)cudaFree(p);}
};
struct Workspace {
    int device=-1;
    bool parallel=false;
    Buffer<double> coords,ledger,centers[4],scalar;
    Buffer<double> snapshots[4];
    bool resident=false;
    int changed=-1, validN[4]{};
    int centerCount[4]{};  // the waters whose center energies a slot holds, 0 for none
    unsigned long long residentPatches=0, residentBases=0, reclaimed=0;
    size_t previousEnd=0;
    Buffer<int> topology;
    double* hostCoords=nullptr;
    size_t hostCoordsCap=0;
    int* hostTopology=nullptr;
    size_t hostTopologyCap=0;
    cudaEvent_t h2dDone=nullptr;
    bool h2dPending=false;
    cudaStream_t lastStream=nullptr;
    std::vector<double> mirror;
    unsigned long long calls=0,terms=0,coordBytes=0,indexBytes=0,scalarBytes=0;
    ~Workspace(){
        if(residentPatches || residentBases || reclaimed)
            std::fprintf(stderr,"MBX_GPU_TRIMER_SLOTS patches=%llu bases=%llu reclaimed_terms=%llu\n",
                         residentPatches,residentBases,reclaimed);
        if(calls)std::fprintf(stderr,"MBX_GPU_WATER_TRIMERS calls=%llu new_terms=%llu coordinate_h2d_bytes=%llu index_h2d_bytes=%llu energy_d2h_bytes=%llu\n",
                              calls,terms,coordBytes,indexBytes,scalarBytes);
        if(lastStream && cudaStreamSynchronize(lastStream)!=cudaSuccess)cudaGetLastError();
        if(h2dDone)cudaEventDestroy(h2dDone);
        if(hostCoords)cudaFreeHost(hostCoords);
        if(hostTopology)cudaFreeHost(hostTopology);
    }
    bool waitH2D(){
        if(!h2dPending)return true;
        if(cudaEventSynchronize(h2dDone)!=cudaSuccess)return false;
        h2dPending=false;
        return true;
    }
    bool ensurePinnedCoords(size_t count){
        if(count<=hostCoordsCap)return true;
        if(!waitH2D())return false;
        const size_t cap=std::max(count,hostCoordsCap+hostCoordsCap/2);
        if(hostCoords){cudaFreeHost(hostCoords);hostCoords=nullptr;hostCoordsCap=0;}
        if(cudaMallocHost(reinterpret_cast<void**>(&hostCoords),cap*sizeof(double))!=cudaSuccess)return false;
        hostCoordsCap=cap;
        return true;
    }
    bool ensurePinnedTopology(size_t count){
        if(count<=hostTopologyCap)return true;
        if(!waitH2D())return false;
        const size_t cap=std::max(count,hostTopologyCap+hostTopologyCap/2);
        if(hostTopology){cudaFreeHost(hostTopology);hostTopology=nullptr;hostTopologyCap=0;}
        if(cudaMallocHost(reinterpret_cast<void**>(&hostTopology),cap*sizeof(int))!=cudaSuccess)return false;
        hostTopologyCap=cap;
        return true;
    }
    bool uploadCoordinates(int n,const double* xyz,cudaStream_t stream){
        const size_t count=9*size_t(n);
        if(mirror.size()!=count){
            if(stream){
                std::memcpy(hostCoords,xyz,count*sizeof(double));
                if(cudaMemcpyAsync(coords.p,hostCoords,count*sizeof(double),cudaMemcpyHostToDevice,stream)!=cudaSuccess){
                    mirror.clear();
                    return false;
                }
            } else {
                if(cudaMemcpy(coords.p,xyz,count*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess){
                    mirror.clear();
                    return false;
                }
            }
            mirror.assign(xyz,xyz+count);coordBytes+=count*sizeof(double);return true;
        }
        // Compare against the actual device geometry. This also detects rollback after a rejected sibling.
        for(int i=0;i<n;){
            if(!std::memcmp(mirror.data()+9*i,xyz+9*i,9*sizeof(double))){++i;continue;}
            int first=i++;
            while(i<n && std::memcmp(mirror.data()+9*i,xyz+9*i,9*sizeof(double)))++i;
            size_t bytes=size_t(i-first)*9*sizeof(double);
            if(stream){
                std::memcpy(hostCoords+9*first,xyz+9*first,bytes);
                if(cudaMemcpyAsync(coords.p+9*first,hostCoords+9*first,bytes,cudaMemcpyHostToDevice,stream)!=cudaSuccess){
                    mirror.clear();
                    return false;
                }
            } else {
                if(cudaMemcpy(coords.p+9*first,xyz+9*first,bytes,cudaMemcpyHostToDevice)!=cudaSuccess){
                    mirror.clear();
                    return false;
                }
            }
            std::memcpy(mirror.data()+9*first,xyz+9*first,bytes);coordBytes+=bytes;
        }
        return true;
    }
};
__device__ inline void image(int i,const int* keys,const double* xyz,Cell cell,double* trimer){
    const double* center=xyz+9*keys[3*i];
    for(int a=0;a<9;++a)trimer[a]=center[a];
    // The host calls FixMonomerCoordinates first. Mirror native GetCloseTrimerImage, which leaves
    // the center unchanged and independently images both neighboring waters to its oxygen.
    for(int j=1;j<=2;++j){
        const double* water=xyz+9*keys[3*i+j];
        if (cell.diagonal) {
            for(int axis=0;axis<3;++axis){
                const double inv=cell.inverse[4*axis];
                const double shift=floor((inv*water[axis]-inv*center[axis])+0.5);
                for(int atom=0;atom<3;++atom)
                    trimer[j*9+3*atom+axis]=cell.box[4*axis]*(inv*water[3*atom+axis]-shift);
            }
        } else {
            // In a skew framework cell, translate the entire OHH unit by the
            // lattice shift of its oxygen, exactly as in GetCloseDimerImage.
            double shift[3];
            for (int axis=0;axis<3;++axis)
                shift[axis]=floor(component(cell.inverse,water,axis)-component(cell.inverse,center,axis)+0.5);
            for (int atom=0;atom<3;++atom) {
                double frac[3];
                for (int axis=0;axis<3;++axis)
                    frac[axis]=component(cell.inverse,water+3*atom,axis)-shift[axis];
                for (int axis=0;axis<3;++axis)
                    trimer[j*9+3*atom+axis]=component(cell.box,frac,axis);
            }
        }
    }
}

__global__ void evaluateNew(int n,const int* keys,const double* xyz,Cell cell,double* result){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
    double trimer[27];image(i,keys,xyz,cell,trimer);
    result[i]=water_trimer_model::energy(trimer);
}

// One cooperative block per changed trimer. Each instruction is the original
// FP64 add or multiply, with exactly the same operands and no reassociation.
__global__ void evaluateParallel(const int* keys,const double* xyz,Cell cell,double* result){
    namespace prog=water_trimer_program;
    extern __shared__ double values[];
    __shared__ double sw;
    if(threadIdx.x==0){
        double trimer[27];image(blockIdx.x,keys,xyz,cell,trimer);
        sw=water_trimer_model::variables(trimer,values);
    }
    for(int i=threadIdx.x;i<1163;i+=blockDim.x)values[36+i]=water_trimer_model::coeffs[i];
    __syncthreads();
    if(sw==0.){if(threadIdx.x==0)result[blockIdx.x]=0.;return;}
    for(int level=0;level<prog::levels;++level){
        for(int i=prog::offsets[level]+threadIdx.x;i<prog::offsets[level+1];i+=blockDim.x){
            const ushort4 op=prog::ops[i];const double l=values[op.x],r=values[op.y];
            values[op.z]=op.w ? l*r : l+r;
        }
        __syncthreads();
    }
    if(threadIdx.x==0)result[blockIdx.x]=sw*values[prog::output];
}
__global__ void sumRows(int n,const int* centers,const int* offsets,const int* ids,const double* ledger,double* sums){
    int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=n)return;
    double energy=0.;
    for(int j=offsets[row];j<offsets[row+1];++j)energy+=ledger[ids[j]];
    sums[centers[row]]=energy;
}
__global__ void total(int n,const double* centers,double* sum){
    double value=0.;for(int i=0;i<n;++i)value+=centers[i];*sum=value;
}
}
extern "C" void* raspa_water_trimer_create(){
    return new(std::nothrow) water_trimer::Workspace;
}
extern "C" void raspa_water_trimer_destroy(void* p){
    auto* w=static_cast<water_trimer::Workspace*>(p);
    if(!w)return;
    // Device memory, pinned pages and the event belong to the device they were made on, which need not be the
    // current one here.
    int previous=-1;
    const bool changed=w->device>=0 && cudaGetDevice(&previous)==cudaSuccess && previous!=w->device;
    if(changed)cudaSetDevice(w->device);
    delete w;
    if(changed)cudaSetDevice(previous);
}
extern "C" int raspa_gpu_water_trimer_set_parallel(void* context,int enabled){
    if(!context)return 1;
    auto& w=*static_cast<water_trimer::Workspace*>(context);
    if(enabled && !w.parallel){
        const auto bytes=water_trimer_program::slots*sizeof(double);
        int device=0,available=0;
        // (the attribute is set for the current device: that has to be the one the workspace is used on)
        if(cudaGetDevice(&device)!=cudaSuccess||(w.device>=0 && w.device!=device)||
           cudaDeviceGetAttribute(&available,cudaDevAttrMaxSharedMemoryPerBlockOptin,device)!=cudaSuccess||
           available < static_cast<int>(bytes+sizeof(double))||
           cudaFuncSetAttribute(water_trimer::evaluateParallel,cudaFuncAttributeMaxDynamicSharedMemorySize,bytes)!=cudaSuccess){
            // (cleared, for a later launch not to report it as its own)
            cudaGetLastError();
            return 1;
        }
        // The attribute was set for this device: the workspace is its from here on. Left unset, a thread that
        // changed device before the first evaluation ran the kernel where the shared memory was never asked for.
        w.device=device;
    }
    w.parallel=enabled!=0;
    return 0;
}
extern "C" int raspa_gpu_water_trimer_resident(void* ctx,int enable,int changed){
    if(!ctx)return 1;
    auto& w=*static_cast<water_trimer::Workspace*>(ctx);
    if(w.resident!=bool(enable)){
        w.mirror.clear();
        for(auto& n:w.validN)n=0;
    }
    w.resident=bool(enable);w.changed=changed;
    return 0;
}
extern "C" int raspa_gpu_water_trimer_triclinic() { return 1; }

// Packed topology: [3*nnew canonical molecule IDs, nrows centers, nrows+1 row offsets, nrefs term IDs].
extern "C" int raspa_gpu_water_trimer_state(void* context,int n,const double* xyz,const double* box,const double* inverse,
        int target,int parent,int first,int nnew,int nrows,int nrefs,const int* packed,double* out){
    using namespace water_trimer;
    if(!context || !out || n<=0 || n>std::numeric_limits<int>::max()/9 || !xyz || !box || !inverse || !packed ||
       target<0 || target>3 || parent>=4 || parent< -1 || target==parent || nnew<0 || nrows<0 || nrows>n ||
       first<0 || first>std::numeric_limits<int>::max()-nnew || nrefs<0 || (parent<0 && nrows!=n))return 1;
    auto& w=*static_cast<Workspace*>(context);
    // A failed runtime call stays the last error of the thread until it is read: every failure below reads it, so
    // that the next launch of another unit, which checks cudaGetLastError(), does not report it as its own.
    const auto unusable=[](){
        cudaGetLastError();
        return 2;
    };
    int now=-1;if(cudaGetDevice(&now)!=cudaSuccess || (w.device>=0 && w.device!=now))return unusable();
    w.device=now;
    // A parent slot without the center energies of these waters gives the sums of another state, or reads past its end.
    if(parent>=0 && (w.centerCount[parent]!=n || w.centers[parent].capacity<size_t(n)))return 1;
    const cudaStream_t stream=raspa_term_returns::shortRangeStream();
    if(w.lastStream!=stream){
        if(cudaStreamSynchronize(w.lastStream)!=cudaSuccess)return unusable();
        w.h2dPending=false;
        w.lastStream=stream;
    }
    if(!w.waitH2D())return unusable();
    const size_t coordCount=9*size_t(n);
    const size_t count=3*size_t(nnew)+2*size_t(nrows)+1+nrefs;
    // A larger coordinate buffer does not keep its contents. Forget the host mirror first: if a later
    // allocation fails, the next call at the old population must not skip the upload into that buffer.
    if(w.coords.capacity<coordCount)w.mirror.clear();
    // The target slot is written over below. It holds a state again once everything has run.
    w.centerCount[target]=0;
    w.validN[target]=0;
    if(!w.coords.reserve(coordCount,false,stream) || !w.topology.reserve(count,false,stream) ||
       !w.ledger.reserve(size_t(first)+nnew,first!=0,stream) ||
       !w.centers[target].reserve(n,false,stream) || !w.scalar.reserve(1,false,stream))return unusable();
    if(stream){
        if(!w.ensurePinnedCoords(coordCount) || !w.ensurePinnedTopology(count))return unusable();
        if(!w.h2dDone && cudaEventCreateWithFlags(&w.h2dDone,cudaEventDisableTiming)!=cudaSuccess)return unusable();
    }
    const auto failAsync=[&](){
        if(stream && cudaStreamSynchronize(stream)!=cudaSuccess)cudaGetLastError();
        // (also where the synchronization succeeds: the call that failed left its error)
        cudaGetLastError();
        w.h2dPending=false;
        return 2;
    };
    // Coordinates, center energies and the PIP ledger use the same immutable slots.
    // The host has checked parent membership, periodic cell and every OHH coordinate.
    // A rejection needs no reverse H2D copy. Clone the selected device state and
    // transfer just the one changed OHH, including all three atoms on a rotation.
    double* activeXYZ=w.coords.p;
    if(w.resident){
        if(!w.snapshots[target].reserve(coordCount,false,stream))return failAsync();
        activeXYZ=w.snapshots[target].p;
        const bool patch=parent>=0 && w.validN[parent]==n && w.changed>=0 && w.changed<n;
        if(patch && cudaMemcpyAsync(activeXYZ,w.snapshots[parent].p,coordCount*sizeof(double),
                                    cudaMemcpyDeviceToDevice,stream)!=cudaSuccess)return failAsync();
        const size_t off=patch ? 9*size_t(w.changed) : 0;
        const size_t bytes=(patch ? 9 : coordCount)*sizeof(double);
        if(stream){
            std::memcpy(w.hostCoords,xyz+off,bytes);
            if(cudaMemcpyAsync(activeXYZ+off,w.hostCoords,bytes,cudaMemcpyHostToDevice,stream)!=cudaSuccess)
                return failAsync();
        }else if(cudaMemcpy(activeXYZ+off,xyz+off,bytes,cudaMemcpyHostToDevice)!=cudaSuccess)return unusable();
        ++(patch ? w.residentPatches : w.residentBases);
        w.coordBytes+=bytes;
    }else if(!w.uploadCoordinates(n,xyz,stream))return failAsync();
    if(parent>=0 && size_t(first)<w.previousEnd)w.reclaimed+=w.previousEnd-size_t(first);
    w.previousEnd=size_t(first)+nnew;
    if(stream){
        std::memcpy(w.hostTopology,packed,count*sizeof(int));
        if(cudaMemcpyAsync(w.topology.p,w.hostTopology,count*sizeof(int),cudaMemcpyHostToDevice,stream)!=cudaSuccess)return failAsync();
        if(cudaEventRecord(w.h2dDone,stream)!=cudaSuccess)return failAsync();
        w.h2dPending=true;
    } else {
        if(cudaMemcpy(w.topology.p,packed,count*sizeof(int),cudaMemcpyHostToDevice)!=cudaSuccess)return unusable();
    }
    // A cache hit returns directly on the host, before this interface.
    if(parent>=0){
        const cudaError_t copyCenters=stream
            ? cudaMemcpyAsync(w.centers[target].p,w.centers[parent].p,n*sizeof(double),cudaMemcpyDeviceToDevice,stream)
            : cudaMemcpy(w.centers[target].p,w.centers[parent].p,n*sizeof(double),cudaMemcpyDeviceToDevice);
        if(copyCenters!=cudaSuccess)return failAsync();
    }
    const int* keys=w.topology.p;
    Cell cell{};
    std::copy_n(box,9,cell.box);
    std::copy_n(inverse,9,cell.inverse);
    cell.diagonal=box[1]==0 && box[2]==0 && box[3]==0 && box[5]==0 && box[6]==0 && box[7]==0;
    auto* nodes=(nnew && nrows) ? raspa_term_returns::reserveGraphNodes(raspa_term_returns::Trimer,stream) : nullptr;
    if(nodes){
        const int* centers=keys+3*size_t(nnew);const int* offsets=centers+nrows;
        if(w.parallel)nodes[0].set(nnew,128,water_trimer_program::slots*sizeof(double),evaluateParallel,keys,activeXYZ,cell,w.ledger.p+first);
        else nodes[0].set((size_t(nnew)+31)/32,32,0,evaluateNew,nnew,keys,activeXYZ,cell,w.ledger.p+first);
        nodes[1].set((nrows+63)/64,64,0,sumRows,nrows,centers,offsets,offsets+nrows+1,w.ledger.p,w.centers[target].p);
        nodes[2].set(1,1,0,total,n,w.centers[target].p,w.scalar.p);
    } else {
      if(nnew && w.parallel)evaluateParallel<<<nnew,128,water_trimer_program::slots*sizeof(double),stream>>>(keys,activeXYZ,cell,w.ledger.p+first);
      else if(nnew)evaluateNew<<<(size_t(nnew)+31)/32,32,0,stream>>>(nnew,keys,activeXYZ,cell,w.ledger.p+first);
      const int* centers=keys+3*size_t(nnew);const int* offsets=centers+nrows;
      if(nrows)sumRows<<<(nrows+63)/64,64,0,stream>>>(nrows,centers,offsets,offsets+nrows+1,w.ledger.p,w.centers[target].p);
      total<<<1,1,0,stream>>>(n,w.centers[target].p,w.scalar.p);
    }
    if(cudaGetLastError()!=cudaSuccess || raspa_term_returns::read(raspa_term_returns::Trimer,out,w.scalar.p,1)!=cudaSuccess){
        // (the reserved nodes are taken back: see raspa_term_returns::cancelGraphNodes)
        if(nodes)raspa_term_returns::cancelGraphNodes(raspa_term_returns::Trimer);
        return failAsync();
    }
    w.centerCount[target]=n;
    if(w.resident)w.validN[target]=n;
    ++w.calls;w.terms+=nnew;w.scalarBytes+=sizeof(double);w.indexBytes+=count*sizeof(int);
    return 0;
}
