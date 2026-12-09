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

namespace water_trimer {
struct Cell { double length[3], inverse[3]; };
template<class T> struct Buffer {
    T* p=nullptr;
    size_t capacity=0;
    bool reserve(size_t n,bool preserve=false) {
        if(n<=capacity)return true;
        size_t size=std::max(n,capacity+capacity/2);
        T* fresh=nullptr;
        if(cudaMalloc(reinterpret_cast<void**>(&fresh),sizeof(T)*size)!=cudaSuccess)return false;
        if(preserve && capacity && cudaMemcpy(fresh,p,sizeof(T)*capacity,cudaMemcpyDeviceToDevice)!=cudaSuccess){
            cudaFree(fresh);return false;
        }
        if(p)cudaFree(p);
        p=fresh;capacity=size;return true;
    }
    ~Buffer(){if(p)cudaFree(p);}
};
struct Workspace {
    int device=-1;
    Buffer<double> coords,ledger,centers[4],scalar;
    Buffer<int> topology;
    std::vector<double> mirror;
    unsigned long long calls=0,terms=0,coordBytes=0,indexBytes=0,scalarBytes=0;
    ~Workspace(){
        if(calls)std::fprintf(stderr,"MBX_GPU_WATER_TRIMERS calls=%llu new_terms=%llu coordinate_h2d_bytes=%llu index_h2d_bytes=%llu energy_d2h_bytes=%llu\n",
                              calls,terms,coordBytes,indexBytes,scalarBytes);
    }
    bool uploadCoordinates(int n,const double* xyz){
        const size_t count=9*size_t(n);
        if(!coords.reserve(count))return false;
        if(mirror.size()!=count){
            if(cudaMemcpy(coords.p,xyz,count*sizeof(double),cudaMemcpyHostToDevice)!=cudaSuccess)return false;
            mirror.assign(xyz,xyz+count);coordBytes+=count*sizeof(double);return true;
        }
        // Compare against the actual device geometry. This also detects rollback after a rejected sibling.
        for(int i=0;i<n;){
            if(!std::memcmp(mirror.data()+9*i,xyz+9*i,9*sizeof(double))){++i;continue;}
            int first=i++;
            while(i<n && std::memcmp(mirror.data()+9*i,xyz+9*i,9*sizeof(double)))++i;
            size_t bytes=size_t(i-first)*9*sizeof(double);
            if(cudaMemcpy(coords.p+9*first,xyz+9*first,bytes,cudaMemcpyHostToDevice)!=cudaSuccess)return false;
            std::memcpy(mirror.data()+9*first,xyz+9*first,bytes);coordBytes+=bytes;
        }
        return true;
    }
};
__global__ void evaluateNew(int n,const int* keys,const double* xyz,Cell cell,double* result){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
    double trimer[27];
    const double* center=xyz+9*keys[3*i];
    for(int a=0;a<9;++a)trimer[a]=center[a];
    // The host calls FixMonomerCoordinates first. Mirror native GetCloseTrimerImage, which leaves
    // the center unchanged and independently images both neighboring waters to its oxygen.
    for(int j=1;j<=2;++j){
        const double* water=xyz+9*keys[3*i+j];
        for(int axis=0;axis<3;++axis){
            double shift=floor((cell.inverse[axis]*water[axis]-cell.inverse[axis]*center[axis])+0.5);
            for(int atom=0;atom<3;++atom)
                trimer[j*9+3*atom+axis]=cell.length[axis]*(cell.inverse[axis]*water[3*atom+axis]-shift);
        }
    }
    result[i]=water_trimer_model::energy(trimer);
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
extern "C" void raspa_water_trimer_destroy(void* p){delete static_cast<water_trimer::Workspace*>(p);}
// Packed topology: [3*nnew canonical molecule IDs, nrows centers, nrows+1 row offsets, nrefs term IDs].
extern "C" int raspa_gpu_water_trimer_state(void* context,int n,const double* xyz,const double* box,const double* inverse,
        int target,int parent,int first,int nnew,int nrows,int nrefs,const int* packed,double* out){
    using namespace water_trimer;
    if(!context || !out || n<=0 || n>std::numeric_limits<int>::max()/9 || !xyz || !box || !inverse || !packed ||
       target<0 || target>3 || parent>=4 || parent< -1 || target==parent || nnew<0 || nrows<0 || nrows>n ||
       first<0 || first>std::numeric_limits<int>::max()-nnew || nrefs<0 || (parent<0 && nrows!=n))return 1;
    auto& w=*static_cast<Workspace*>(context);
    int now=-1;if(cudaGetDevice(&now)!=cudaSuccess || (w.device>=0 && w.device!=now))return 2;
    w.device=now;
    const size_t count=3*size_t(nnew)+2*size_t(nrows)+1+nrefs;
    if(!w.uploadCoordinates(n,xyz) || !w.topology.reserve(count) || !w.ledger.reserve(size_t(first)+nnew,first!=0) ||
       !w.centers[target].reserve(n) || !w.scalar.reserve(1))return 2;
    if(cudaMemcpy(w.topology.p,packed,count*sizeof(int),cudaMemcpyHostToDevice)!=cudaSuccess)return 2;
    // A cache hit returns directly on the host, before this interface.
    if(parent>=0 && cudaMemcpy(w.centers[target].p,w.centers[parent].p,n*sizeof(double),cudaMemcpyDeviceToDevice)!=cudaSuccess)return 2;
    const int* keys=w.topology.p;
    Cell cell{{box[0],box[4],box[8]},{inverse[0],inverse[4],inverse[8]}};
    if(nnew)evaluateNew<<<(size_t(nnew)+31)/32,32>>>(nnew,keys,w.coords.p,cell,w.ledger.p+first);
    const int* centers=keys+3*size_t(nnew);const int* offsets=centers+nrows;
    if(nrows)sumRows<<<(nrows+63)/64,64>>>(nrows,centers,offsets,offsets+nrows+1,w.ledger.p,w.centers[target].p);
    total<<<1,1>>>(n,w.centers[target].p,w.scalar.p);
    if(cudaGetLastError()!=cudaSuccess || cudaMemcpy(out,w.scalar.p,sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)return 2;
    ++w.calls;w.terms+=nnew;w.scalarBytes+=sizeof(double);w.indexBytes+=count*sizeof(int);
    return 0;
}
