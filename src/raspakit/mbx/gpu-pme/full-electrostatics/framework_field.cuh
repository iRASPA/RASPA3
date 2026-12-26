#pragma once

#include "../framework_field_cuda.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace framework_cuda {
using full_electrostatics::Buffer;
using full_electrostatics::checkCuda;

// Called only for a new immutable operator. Failure to fit its input data leaves
// the caller free to use the ordinary host implementation for this calculation.
template<class T> bool try_allocate(Buffer<T>& buffer, std::size_t n) {
    const auto status = cudaMalloc(reinterpret_cast<void**>(&buffer.p), n*sizeof(T));
    if (status == cudaErrorMemoryAllocation) { cudaGetLastError(); return false; }
    checkCuda(status, "allocate rigid-framework data");
    buffer.capacity = n;
    return true;
}

struct Geometry {
    int dims[3];
    double lattice[9], dual[9], alpha, cutoff2;
};

struct SiteSet {
    Buffer<double3> xyz, field;
    Buffer<double> phi;
    Buffer<int> slots;
    int count = 0, mask = 0;

    void reserve(int sites, bool save) {
        // What was kept is overwritten below: it counts again once the caller has queued all of the new.
        count = 0;
        // (the index has at least two slots per site, a power of two of them that has to fit the mask)
        constexpr int maximumSites = 1 << 30;
        if (sites < 0 || sites > maximumSites) throw std::length_error("too many framework field sites");
        phi.reserve(sites);
        field.reserve(sites);
        if (save) {
            xyz.reserve(sites);
            std::size_t size = 2;
            while (size < 2*static_cast<std::size_t>(sites)) size *= 2;
            slots.reserve(size);
            mask = static_cast<int>(size - 1);
            checkCuda(cudaMemsetAsync(slots.p, 0xff, size*sizeof(int)), "clear framework site index");
        }
    }
};

__device__ bool equal_site(const double3& a, const double3& b) {
    return __double_as_longlong(a.x) == __double_as_longlong(b.x) &&
           __double_as_longlong(a.y) == __double_as_longlong(b.y) &&
           __double_as_longlong(a.z) == __double_as_longlong(b.z);
}

__device__ unsigned site_hash(const double3& p) {
    // FNV-1a on the six coordinate words; a slot match always compares all 192 bits.
    unsigned h = 2166136261u;
    const double coord[3] = {p.x, p.y, p.z};
    for (int d=0; d<3; ++d) {
        const double c=coord[d];
        const unsigned long long bits = static_cast<unsigned long long>(__double_as_longlong(c));
        h = (h ^ static_cast<unsigned>(bits)) * 16777619u;
        h = (h ^ static_cast<unsigned>(bits >> 32)) * 16777619u;
    }
    return h ^ (h >> 16);
}

__device__ int find_site(int i, double3 p, const double3* previous, int count, const int* slots, int mask) {
    if (count == 0) return -1;
    if (i < count && equal_site(p, previous[i])) return i;
    unsigned index = site_hash(p) & mask;
    for (;;) {
        const int j = slots[index];
        if (j < 0 || equal_site(p, previous[j])) return j;
        index = (index + 1u) & mask;
    }
}

__global__ void index_sites(int n, const double3* xyz, int* slots, int mask) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i >= n) return;
    unsigned k = site_hash(xyz[i]) & mask;
    while (atomicCAS(slots+k, -1, i) != -1) k = (k+1u) & mask;
}

__device__ double dot_row(const double* a, double3 v) {
    return a[0]*v.x + a[1]*v.y + a[2]*v.z;
}

__global__ void sample(Geometry g, int nhost, const double3* host, const double* charges, const double* mesh,
                       const double3* sites, const double3* oldXYZ, const double* oldPhi, const double3* oldField,
                       int oldCount, const int* slots, int mask, double3* saveXYZ, double* phi, double3* field,
                       unsigned long long* hits, bool esp) {
    const int i = blockIdx.x, t = threadIdx.x;
    const double3 p = sites[i];
    __shared__ int previous;
    __shared__ co2_reciprocal::Axis a[3];
    __shared__ double scratch[co2_full::threads / 32];
    if (!t) {
        previous = find_site(i, p, oldXYZ, oldCount, slots, mask);
        if (saveXYZ) saveXYZ[i] = p;
        if (previous >= 0) {
            phi[i] = oldPhi[previous];
            field[i] = oldField[previous];
            if (hits) atomicAdd(hits, 1ULL);
        }
    }
    __syncthreads();
    if (previous >= 0) return;
    if (t < 3) {
        const double f=dot_row(g.dual+3*t,p);
        a[t]=esp?co2_reciprocal::esp_axis(f,g.dims[t]):co2_reciprocal::spline_axis(f,g.dims[t]);
    }
    __syncthreads();

    double v=0.0, fx=0.0, fy=0.0, fz=0.0;
    double d0=0.0, d1=0.0, d2=0.0;
    constexpr int o = co2_reciprocal::Order;
    for (int k=t; k<o*o*o; k+=blockDim.x) {
        const int x=k%o, y=(k/o)%o, z=k/(o*o);
        const int j=(a[2].indices[z]*g.dims[1]+a[1].indices[y])*g.dims[0]+a[0].indices[x];
        const double u=mesh[j], ax=a[0].value[x], ay=a[1].value[y], az=a[2].value[z];
        v  += u*ax*ay*az;
        d0 -= u*a[0].gradient[x]*ay*az;
        d1 -= u*ax*a[1].gradient[y]*az;
        d2 -= u*ax*ay*a[2].gradient[z];
    }
    // spline_axis returns derivatives with respect to fractional coordinates.
    fx = d0*g.dual[0]+d1*g.dual[3]+d2*g.dual[6];
    fy = d0*g.dual[1]+d1*g.dual[4]+d2*g.dual[7];
    fz = d0*g.dual[2]+d1*g.dual[5]+d2*g.dual[8];
    for (int j=t; j<nhost; j+=blockDim.x) {
        const double3 delta = make_double3(p.x-host[j].x, p.y-host[j].y, p.z-host[j].z);
        const double n0=nearbyint(dot_row(g.dual,delta)), n1=nearbyint(dot_row(g.dual+3,delta)),
                     n2=nearbyint(dot_row(g.dual+6,delta));
        // Subtract each lattice shift in the same order as MBXHost::Field::sample.
        const double x=((delta.x-n0*g.lattice[0])-n1*g.lattice[3])-n2*g.lattice[6];
        const double y=((delta.y-n0*g.lattice[1])-n1*g.lattice[4])-n2*g.lattice[7];
        const double z=((delta.z-n0*g.lattice[2])-n1*g.lattice[5])-n2*g.lattice[8];
        const double r2=x*x+y*y+z*z;
        if (r2 >= g.cutoff2) continue;
        // A site on an atom of the framework has no potential and no field: neither may look like a number.
        if (r2 == 0.0) { v=fx=fy=fz=CUDART_NAN; continue; }
        const double r=sqrt(r2), ar=g.alpha*r;
        const auto radial=esp ? co2_esp::radial(r,sqrt(g.cutoff2)) : co2_esp::Radial{};
        const double screened=esp?radial.potential:erfc(ar)/r;
        const double h=esp?radial.h:2.0*co2_full::invsqrtpi*g.alpha*exp(-ar*ar);
        const double c=charges[j]*(screened+h)/r2;
        v += charges[j]*screened;
        fx += c*x; fy += c*y; fz += c*z;
    }
    v=co2_full::block_sum(v,scratch); fx=co2_full::block_sum(fx,scratch);
    fy=co2_full::block_sum(fy,scratch); fz=co2_full::block_sum(fz,scratch);
    if (!t) { phi[i]=v; field[i]=make_double3(fx,fy,fz); }
}
}  // namespace framework_cuda

struct mbx_gpu_framework_field {
    int device=0, nhost=0, last=0;
    bool reuse=false, report=false;
    framework_cuda::Geometry geometry{};
    framework_cuda::Buffer<double3> host;
    framework_cuda::Buffer<double> charges, mesh;
    framework_cuda::Buffer<unsigned long long> hits;
    framework_cuda::SiteSet states[2];
    co2_reciprocal::Operator espHost;
    framework_cuda::SiteSet espStates[2];
    int espLast=0; unsigned long long espCalls=0, espProbed=0;
    bool espHostReady=false;
    unsigned long long calls=0, probed=0;

    void evaluateESP(int n,const double3* xyz,const double* cell,const int* dims,double cutoff,
                     const double* influence,
                     const double*& phi,const double*& field) {
        int currentDevice;
        framework_cuda::checkCuda(cudaGetDevice(&currentDevice),"validate ESP framework device");
        if(currentDevice!=device || !std::equal(cell,cell+9,geometry.lattice) || cutoff*cutoff!=geometry.cutoff2)
            throw std::runtime_error("ESP rigid-framework cache does not match cell");
        if(!espHostReady){
            espHost.prepare(nhost,reinterpret_cast<double*>(host.p),cell,dims,6,geometry.alpha,influence,1,0,cutoff);
            espHost.apply(charges.p,nullptr,nullptr,nullptr);
            espHostReady=true;
        }
        auto g=geometry;
        std::copy_n(espHost.dimensions(),3,g.dims);
        auto& prev=espStates[espLast]; auto& next=espStates[1-espLast];
        next.reserve(n,reuse);
        framework_cuda::sample<<<n,co2_full::threads>>>(g,nhost,host.p,charges.p,espHost.potentialGrid(),xyz,
            prev.xyz.p,prev.phi.p,prev.field.p,reuse?prev.count:0,prev.slots.p,prev.mask,
            reuse?next.xyz.p:nullptr,next.phi.p,next.field.p,report?hits.p:nullptr,true);
        framework_cuda::checkCuda(cudaGetLastError(),"sample ESP rigid-framework field");
        if(reuse){
            framework_cuda::index_sites<<<(n+127)/128,128>>>(n,next.xyz.p,next.slots.p,next.mask);
            framework_cuda::checkCuda(cudaGetLastError(),"index ESP framework sites");
        }
        next.count=reuse?n:0; espLast=1-espLast;
        ++calls; probed+=n; ++espCalls; espProbed+=n;
        phi=next.phi.p;field=reinterpret_cast<const double*>(next.field.p);
    }
    // 'dims' is the mesh of the molecules. It need not be the mesh of the framework, which the sampling below
    // reads from the geometry alone: the two are made from the same density by different code, and a length next
    // to a whole number of points can give one more to one of them (as in device/mbx_device_electrostatics.cpp).
    void evaluate(int n, const double3* xyz, const double* cell, const int* /*dims*/, int order,
                  double alpha, double cutoff, const double*& phi, const double*& field) {
        int currentDevice;
        framework_cuda::checkCuda(cudaGetDevice(&currentDevice), "validate framework CUDA device");
        if (currentDevice != device || order != co2_reciprocal::Order || alpha != geometry.alpha ||
            cutoff*cutoff != geometry.cutoff2 || !std::equal(cell,cell+9,geometry.lattice))
            throw std::invalid_argument("framework grid does not match the active CUDA electrostatics context");
        auto& prev=states[last]; auto& next=states[1-last];
        next.reserve(n,reuse);
        framework_cuda::sample<<<n,co2_full::threads>>>(geometry,nhost,host.p,charges.p,mesh.p,xyz,
            prev.xyz.p,prev.phi.p,prev.field.p,reuse?prev.count:0,prev.slots.p,prev.mask,
            reuse?next.xyz.p:nullptr,next.phi.p,next.field.p,report?hits.p:nullptr,false);
        framework_cuda::checkCuda(cudaGetLastError(),"sample framework at guest electrostatic sites");
        if (reuse) {
            framework_cuda::index_sites<<<(n+127)/128,128>>>(n,next.xyz.p,next.slots.p,next.mask);
            framework_cuda::checkCuda(cudaGetLastError(),"index exact framework site coordinates");
        }
        next.count=reuse?n:0;
        last=1-last;
        ++calls; probed+=n;
        phi=next.phi.p; field=reinterpret_cast<const double*>(next.field.p);
    }
};

namespace framework_cuda { static thread_local mbx_gpu_framework_field* active=nullptr; }

extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_create(const int* dims,const double* lattice9,
    const double* dual9,const double* grid,std::size_t nhost,const double* host_xyz,const double* host_q,
    double alpha,int order,double cutoff2) {
    using framework_cuda::checkCuda;
    if (!dims || !lattice9 || !dual9 || !grid || !host_xyz || !host_q || !nhost || nhost > INT_MAX-128 ||
        order != co2_reciprocal::Order || !(alpha>0.0) || !(cutoff2>0.0))
        throw std::invalid_argument("invalid rigid-framework CUDA field");
    for (int i=0;i<3;++i) if (dims[i] < order) throw std::invalid_argument("invalid framework mesh dimensions");
    if (dims[0] > (INT_MAX-127)/dims[1]/dims[2]) throw std::overflow_error("framework mesh is too large");
    auto f=std::make_unique<mbx_gpu_framework_field>();
    checkCuda(cudaGetDevice(&f->device),"select framework CUDA device");
    f->nhost=static_cast<int>(nhost);
    std::copy_n(dims,3,f->geometry.dims); std::copy_n(lattice9,9,f->geometry.lattice);
    std::copy_n(dual9,9,f->geometry.dual);
    f->geometry.alpha=alpha; f->geometry.cutoff2=cutoff2;
    const auto points = static_cast<std::size_t>(dims[0])*dims[1]*dims[2];
    const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
    f->report=flag && std::strcmp(flag,"1")==0;
    if (!framework_cuda::try_allocate(f->host,nhost) || !framework_cuda::try_allocate(f->charges,nhost) ||
        !framework_cuda::try_allocate(f->mesh,points) || (f->report && !framework_cuda::try_allocate(f->hits,1)))
        return nullptr;
    checkCuda(cudaMemcpy(f->host.p,host_xyz,nhost*3*sizeof(double),cudaMemcpyHostToDevice),"upload framework coordinates");
    f->charges.upload(host_q,nhost);
    f->mesh.upload(grid,points);
    if (f->report) {
        checkCuda(cudaMemset(f->hits.p,0,sizeof(unsigned long long)),"clear framework hit counter");
    }
    return f.release();
}

extern "C" void mbx_gpu_framework_field_set_site_reuse(mbx_gpu_framework_field* f,bool active) noexcept {
    if (f && f->reuse != active) {
        f->states[0].count=f->states[1].count=0;
        f->espStates[0].count=f->espStates[1].count=0;
        f->reuse=active;
    }
}

extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_set_active(mbx_gpu_framework_field* f) noexcept {
    auto* old=framework_cuda::active; framework_cuda::active=f; return old;
}

extern "C" mbx_gpu_framework_field* mbx_gpu_framework_field_active() noexcept { return framework_cuda::active; }

extern "C" void mbx_gpu_framework_field_destroy(mbx_gpu_framework_field* f) noexcept {
    if (!f) return;
    if (framework_cuda::active==f) framework_cuda::active=nullptr;
    int previous=f->device;
    const bool switched=cudaGetDevice(&previous)==cudaSuccess && previous!=f->device;
    if (switched) cudaSetDevice(f->device);
    if (f->report) {
        if(f->espCalls) std::fprintf(stderr,"MBX_CO2_ESP_FRAMEWORK calls=%llu probed_sites=%llu\n",f->espCalls,f->espProbed);
        unsigned long long hits=0;
        if (cudaMemcpy(&hits,f->hits.p,sizeof(hits),cudaMemcpyDeviceToHost)==cudaSuccess)
            std::fprintf(stderr,"MBX_GPU_FRAMEWORK_FIELD_STATS uploads=1 calls=%llu probed_sites=%llu "
                         "site_hits=%llu site_evaluations=%llu\n",f->calls,f->probed,hits,f->probed-hits);
    }
    delete f;
    if (switched) cudaSetDevice(previous);
}

extern "C" void mbx_gpu_framework_field_sample(mbx_gpu_framework_field* f, int nsites, const double* device_xyz,
    const double* cell, const int* dims, int order, double alpha, double cutoff, const double** device_phi,
    const double** device_field) {
    if (!f || nsites <= 0 || !device_xyz || !cell || !dims || !device_phi || !device_field)
        throw std::invalid_argument("invalid device framework field request");
    f->evaluate(nsites, reinterpret_cast<const double3*>(device_xyz), cell, dims, order, alpha, cutoff,
                *device_phi, *device_field);
}
