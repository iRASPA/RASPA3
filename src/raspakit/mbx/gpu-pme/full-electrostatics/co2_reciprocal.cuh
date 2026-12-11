#pragma once
#include "influence_layout.cuh"
#include <cuda_runtime.h>
#include <cufft.h>
#include <cmath>
#include <cstddef>
#include <climits>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <stdexcept>
#include <string>

// Order-six Coulomb mesh in a periodic cell.
// MBX supplies its own reciprocal influence factors for this cell and FFT grid.
#include "co2_esp.cuh"
namespace co2_reciprocal {
constexpr int Order = 6;
constexpr int Threads = 64;
struct Axis {
    int indices[Order];
    double value[Order], gradient[Order];
};
struct Grid {
    bool esp=false;
    int n[3];
    double inv[9];
};
inline void cuda_ok(cudaError_t error, const char* site) {
    if (error == cudaSuccess) return;
    cudaGetLastError();  // (read, so that it is not found by the next call: see checkCuda)
    throw std::runtime_error(std::string(site) + ": " + cudaGetErrorString(error));
}
inline void fft_ok(cufftResult error, const char* site) {
    if (error == CUFFT_SUCCESS) return;
    cudaGetLastError();  // (cuFFT can leave an error of the runtime too: read, as in cuda_ok)
    throw std::runtime_error(std::string(site) + ": cuFFT code " + std::to_string(int(error)));
}

__device__ Axis spline_axis(double fractional, int dim) {
    double s = fractional - static_cast<double>(1.e-6f);
    s = (s - floor(s))*dim;
    int start = int(s);
    double f = s - start;
    double b[Order] = {1-f,f,0.0,0.0,0.0,0.0};
    Axis row;
    // Recurrence and fractional origin from helPME::BSpline and makeBSplines.
    for (int n=3; n<=Order; ++n) {
        if (n==Order) {
            row.gradient[0] = -b[0];
            for (int j=1; j<Order-1; ++j) row.gradient[j] = b[j-1] - b[j];
            row.gradient[Order-1] = b[Order-2];
        }
        const double den = 1.0 / (n-1);
        b[n-1] = den*f*b[n-2];
        for (int j=1; j<n-1; ++j)
            b[n-j-1] = den*((f+j)*b[n-j-2]+(n-j-f)*b[n-j-1]);
        b[0] *= den*(1-f);
    }
    for (int t=0;t<Order;++t) {
        row.indices[t] = (start+t)%dim;
        row.value[t] = b[t];
        row.gradient[t] *= dim;
    }
    return row;
}

__device__ Axis esp_axis(double fractional, int dim) {
    const double pos=(fractional-floor(fractional))*dim;
    const int base=int(floor(pos))-Order/2+1;
    Axis result;
    for(int j=0;j<Order;++j) {
        const double u=(pos-(base+j))*(2./Order);
        result.indices[j]=(base+j+dim)%dim;
        result.value[j]=co2_esp::windowShape(u*u);
        result.gradient[j]=co2_esp::windowPrimeOverX(u*u)*u*(2.*dim/Order);
    }
    return result;
}
__global__ void make_axes(int sites, Grid g, const double* xyz, Axis* axes) {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= sites*3) return;
    int d = k%3, dim = g.n[d];
    const double* r = xyz + (k/3)*3;
    const double pos=r[0]*g.inv[d] + r[1]*g.inv[3+d] + r[2]*g.inv[6+d];
    axes[k]=g.esp ? esp_axis(pos,dim) : spline_axis(pos,dim);
}
__global__ void assign(Grid g, const Axis* axes, const double* charge, const double* mu, double* grid, const int* active=nullptr) {
    int site = blockIdx.x;
    if (active && site>=*active) return;
    const Axis* ax = axes+3*site;
    const double q = charge ? charge[site] : 0.0;
    double mf[3] = {};
    if (mu) for (int d=0; d<3; ++d)
        for (int c=0; c<3; ++c) mf[d] += mu[3*site+c] * g.inv[3*c+d];
    const double mx=mf[0], my=mf[1], mz=mf[2];
    if (!(q || mx || my || mz)) return;
    for (int t=threadIdx.x;t<Order*Order*Order;t+=blockDim.x) {
        int x=t%Order, y=(t/Order)%Order, z=t/(Order*Order);
        double a=ax[0].value[x], b=ax[1].value[y], c=ax[2].value[z];
        double v=q*a*b*c;
        if (mu) v += mx*ax[0].gradient[x]*b*c + my*a*ax[1].gradient[y]*c + mz*a*b*ax[2].gradient[z];
        int index=(ax[2].indices[z]*g.n[1]+ax[1].indices[y])*g.n[0]+ax[0].indices[x];
        atomicAdd(grid+index, v);
    }
}
__global__ void multiply(Grid g, const double* influence, cufftDoubleComplex* data, int count) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=count) return;
    if (!k) { data[0]=make_cuDoubleComplex(0,0); return; }
    int half=g.n[0]/2+1, x=k%half, y=(k/half)%g.n[1], z=k/(half*g.n[1]);
    double v=influence[(y*half+x)*g.n[2]+z];
    if (x==0 || 2*x==g.n[0]) {
        int yy=(g.n[1]-y)%g.n[1], zz=(g.n[2]-z)%g.n[2];
        v=0.5*v+0.5*influence[(yy*half+x)*g.n[2]+zz];
    }
    data[k].x*=v; data[k].y*=v;
}
__global__ void interpolate(Grid g,const Axis* axes,const double* grid,double* phi,double* field,const int* active=nullptr) {
    int site=blockIdx.x, lane=threadIdx.x;
    if (active && site>=*active) return;
    const Axis* ax=axes+3*site;
    double v=0, ex=0, ey=0, ez=0;
    for (int t=lane;t<Order*Order*Order;t+=Threads) {
        int x=t%Order, y=(t/Order)%Order, z=t/(Order*Order);
        int index=(ax[2].indices[z]*g.n[1]+ax[1].indices[y])*g.n[0]+ax[0].indices[x];
        double u=grid[index], a=ax[0].value[x], b=ax[1].value[y], c=ax[2].value[z];
        if (phi) v+=u*a*b*c;
        if (field) {
            ex-=u*ax[0].gradient[x]*b*c;
            ey-=u*a*ax[1].gradient[y]*c;
            ez-=u*a*b*ax[2].gradient[z];
        }
    }
    __shared__ double sums[4][Threads];
    sums[0][lane]=v; sums[1][lane]=ex; sums[2][lane]=ey; sums[3][lane]=ez;
    __syncthreads();
    for (int stride=Threads/2;stride;stride/=2) {
        if (lane<stride) for(int j=0;j<4;++j) sums[j][lane]+=sums[j][lane+stride];
        __syncthreads();
    }
    if (!lane) {
        if (phi) phi[site]=sums[0][0];
        if (field) for(int c=0;c<3;++c)
            field[3*site+c] = g.inv[3*c]*sums[1][0] + g.inv[3*c+1]*sums[2][0] + g.inv[3*c+2]*sums[3][0];
    }
}
class Operator {
public:
    Operator()=default;
    Operator(const Operator&)=delete;
    Operator& operator=(const Operator&)=delete;
    ~Operator(){
        if (reportStats && preparations)
            std::fprintf(stderr, "MBX_GPU_CO2_SPLINE_STATS prepares=%llu allocations=%llu size_change_reuses=%llu capacity_sites=%d\n",
                         preparations, allocations, sizeChangeReuses, capacity);
        release();
    }
    void prepare(int nsites,const double* d_xyz_aos,const double cell[9],const int mesh[3],
                 int order,double alpha,const double* host_influence_yxz,int reuseOverride=-1,int reservedSites=0,double espCutoff=0) {
        int espDims[3];
        if(espCutoff>0) {
            for(int a=0;a<3;++a) espDims[a]=co2_esp::meshDimension(std::sqrt(cell[3*a]*cell[3*a]+cell[3*a+1]*cell[3*a+1]+cell[3*a+2]*cell[3*a+2]),espCutoff);
            mesh=espDims;
        }
        const bool reuseSplines = reuseOverride >= 0 ? reuseOverride != 0 : environmentReuse;
        if (order!=Order || nsites<=0 || !host_influence_yxz)
            throw std::invalid_argument("Full GPU electrostatics requires a six-point PME spline and native influence");
        // make_axes uses 3 * sites + 127 for its rounded launch grid.
        constexpr int maxSites = (INT_MAX - 127) / 3;
        if (nsites > maxSites) throw std::overflow_error("CO2 PME site count exceeds kernel indexing");
        const bool requestedLayout = mbx_gpu_get_influence_layout();
        bool changed = requestedLayout != layoutEnabled || !influenceReady || alpha!=kappa || espCutoff!=previousCutoff;
        for (int d=0;d<3;++d) {
            if (mesh[d]<order) throw std::invalid_argument("Invalid PME dimensions");
            changed |= g.n[d]!=mesh[d];
        }
        for (int k=0;k<9;++k) changed |= lattice[k]!=cell[k];
        // The CUDA kernels index the mesh using int, including rounded block counts.
        if (mesh[0] > (INT_MAX - 127) / mesh[1] / mesh[2])
            throw std::overflow_error("GPU electrostatics mesh exceeds 32-bit kernel indexing");
        if (changed) {
            ++graphGeneration;
            // The plans and the grids follow from the mesh dimensions alone: a new cell on the same mesh (a volume
            // move) only needs its influence function. (They were all made again. 'influence' is the last
            // allocation: without it an earlier attempt failed part way.)
            const bool resize = !influence || g.n[0]!=mesh[0] || g.n[1]!=mesh[1] || g.n[2]!=mesh[2];
            if (resize) releaseGrid();
            influenceReady = false;
            // Cell vectors are rows. Fractional row coordinates are r_cart * inverse(cell).
            double det=cell[0]*(cell[4]*cell[8]-cell[5]*cell[7]) -
                       cell[1]*(cell[3]*cell[8]-cell[5]*cell[6]) +
                       cell[2]*(cell[3]*cell[7]-cell[4]*cell[6]);
            if (!(det>0)) throw std::invalid_argument("Invalid PME lattice determinant");
            for(int i=0;i<3;++i) {
                g.n[i]=mesh[i];
                for(int j=0;j<3;++j) {
                    int a=(j+1)%3,b=(j+2)%3,c=(i+1)%3,d=(i+2)%3;
                    g.inv[3*i+j]=(cell[3*a+c]*cell[3*b+d]-cell[3*a+d]*cell[3*b+c])/det;
                    lattice[3*i+j]=cell[3*i+j];
                }
            }
            kappa=alpha;
            g.esp=espCutoff>0;
            previousCutoff=espCutoff;
            if (resize) {
                real_count=g.n[0]*g.n[1]*g.n[2];
                freq_count=(g.n[0]/2+1)*g.n[1]*g.n[2];
                fft_ok(cufftPlan3d(&forward,g.n[2],g.n[1],g.n[0],CUFFT_D2Z),"CO2 PME forward plan");
                hasForward=true;
                fft_ok(cufftPlan3d(&backward,g.n[2],g.n[1],g.n[0],CUFFT_Z2D),"CO2 PME inverse plan");
                hasBackward=true;
                cuda_ok(cudaMalloc(&real,real_count*sizeof(double)),"CO2 PME grid");
                cuda_ok(cudaMalloc(&freq,freq_count*sizeof(cufftDoubleComplex)),"CO2 PME complex grid");
                cuda_ok(cudaMalloc(&influence,freq_count*sizeof(double)),"CO2 PME influence");
            }
            std::vector<double> espWeights;
            if(g.esp) {
                espWeights=co2_esp::influence(mesh,g.inv,det,espCutoff);
                host_influence_yxz=espWeights.data();
                if (reportStats) std::fprintf(stderr,"MBX_CO2_ESP_MESH %d %d %d cutoff=%.9g split=12.024 window=14.5 P=6\n",mesh[0],mesh[1],mesh[2],espCutoff);
            }
            if (requestedLayout) {
                // The reciprocal work array has no live FFT values during setup.
                double* raw = reinterpret_cast<double*>(freq);
                cuda_ok(cudaMemcpy(raw, host_influence_yxz, freq_count*sizeof(double), cudaMemcpyHostToDevice),
                        "upload native reciprocal influence for layout");
                mbx_influence_layout::reorder<<<(freq_count+127)/128,128>>>(
                    g.n[0],g.n[1],g.n[2],raw,influence,freq_count);
                cuda_ok(cudaGetLastError(),"launch reciprocal influence layout");
                // A captured solver can consume this table on a nonblocking stream.
                cuda_ok(cudaStreamSynchronize(nullptr),"prepare reciprocal influence layout");
            } else {
            cuda_ok(cudaMemcpy(influence,host_influence_yxz,freq_count*sizeof(double),cudaMemcpyHostToDevice),"CO2 PME native influence upload");
            }
            layoutEnabled = requestedLayout;
            if (std::getenv("RASPA_INFLUENCE_LAYOUT_REPORT"))
                std::fprintf(stderr, "MBX_INFLUENCE_LAYOUT %s enabled=%d mesh=%dx%dx%d\n",
                             "co2", int(layoutEnabled), g.n[0], g.n[1], g.n[2]);
            influenceReady = true;
        }
        if (reservedSites ? reservedSites>capacity : (reuseSplines ? nsites > capacity : nsites != sites)) {
            const int grown = capacity + capacity / 2;
            int requested = reuseSplines ? std::max(nsites, std::min(maxSites, grown)) : nsites;
            requested=std::max(requested,reservedSites);
            ++graphGeneration;
            if (axes) cuda_ok(cudaFree(axes),"release CO2 splines");
            axes=nullptr; capacity=sites=0;
            auto allocate = [&](int count) {
                return cudaMalloc(&axes, static_cast<std::size_t>(count) * 3 * sizeof(Axis));
            };
            cudaError_t status = allocate(requested);
            if (status == cudaErrorMemoryAllocation && requested > nsites) {
                cudaGetLastError();
                requested = nsites;
                status = allocate(requested);
            }
            cuda_ok(status,"CO2 PME spline allocation");
            capacity=requested;
            if (reportStats) ++allocations;
        } else if (reportStats && nsites != sites) {
            ++sizeChangeReuses;
        }
        sites=nsites;
        if (reportStats) ++preparations;
        make_axes<<<(3*sites+127)/128,128>>>(sites,g,d_xyz_aos,axes);
        cuda_ok(cudaGetLastError(),"CO2 PME site geometry");
    }
    unsigned long long graphGeneration{};
    void setPlanStream(cudaStream_t stream) {
        fft_ok(cufftSetStream(forward,stream),"set PCG forward plan stream");
        fft_ok(cufftSetStream(backward,stream),"set PCG inverse plan stream");
    }
    void apply(const double* d_charge,const double* d_mu,double* d_phi,double* d_field,cudaStream_t stream=nullptr,int extent=0,const int* active=nullptr) {
        const int launchSites=active ? extent : sites;
        cuda_ok(cudaMemsetAsync(real,0,real_count*sizeof(double),stream),"CO2 PME zero");
        assign<<<launchSites,Threads,0,stream>>>(g,axes,d_charge,d_mu,real,active);
        cuda_ok(cudaGetLastError(),"CO2 PME spread");
        fft_ok(cufftExecD2Z(forward,real,freq),"CO2 PME forward FFT");
        if (layoutEnabled)
            mbx_influence_layout::multiply<<<(freq_count+127)/128,128,0,stream>>>(influence,freq,freq_count);
        else
        multiply<<<(freq_count+127)/128,128,0,stream>>>(g,influence,freq,freq_count);
        cuda_ok(cudaGetLastError(),"CO2 PME influence");
        fft_ok(cufftExecZ2D(backward,freq,real),"CO2 PME inverse FFT");
        if(!d_phi && !d_field) return;
        interpolate<<<launchSites,Threads,0,stream>>>(g,axes,real,d_phi,d_field,active);
        cuda_ok(cudaGetLastError(),"CO2 PME interpolate");
    }
    const int* dimensions() const {return g.n;}
    const double* potentialGrid() const {return real;}
private:
    double previousCutoff=0;
    void releaseGrid() {
        // (0 is a handle of cuFFT like any other, the first of a process: whether a plan was made is kept apart)
        if(hasForward) cufftDestroy(forward);
        if(hasBackward) cufftDestroy(backward);
        forward=backward=0;
        hasForward=hasBackward=false;
        if(real) cudaFree(real);
        if(freq) cudaFree(freq);
        if(influence) cudaFree(influence);
        real=nullptr; freq=nullptr; influence=nullptr;
    }
    void release() {
        releaseGrid();
        if(axes) cudaFree(axes);
        axes=nullptr; capacity=sites=0;
    }
    static bool enabled(const char* name) {
        const char* value = std::getenv(name);
        return value && std::strcmp(value, "1") == 0;
    }
    const bool environmentReuse = enabled("MBX_GPU_CO2_SPLINE_REUSE");
    const bool reportStats = enabled("MBX_GPU_PME_REUSE_STATS");
    unsigned long long preparations=0, allocations=0, sizeChangeReuses=0;
    int capacity=0;
    bool layoutEnabled = false;
    bool influenceReady = false;
    Grid g{};
    int sites=0,real_count=0,freq_count=0;
    double kappa=0, lattice[9]{};
    cufftHandle forward=0,backward=0;
    bool hasForward=false,hasBackward=false;
    Axis* axes=nullptr;
    double* real=nullptr; double* influence=nullptr;
    cufftDoubleComplex* freq=nullptr;
};
}  // namespace co2_reciprocal
