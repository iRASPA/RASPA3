// Energy-only, periodic MB-pol water. Model and units follow the
// pinned MBX fields.cpp and electrostatics.cpp. Lengths in Angstrom.
#define MBX_GPU_PME_COMPANION
#include "../guest_pme_cuda.h"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <algorithm>
extern "C" int mbx_gpu_get_water_damping_table() noexcept;
#include <type_traits>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <cstddef>
#include <stdexcept>
#include <string>
#include "water_reciprocal.cuh"
#include "device_workspace.cuh"
#include "induction_streams.cuh"
#include "../batched_induction_checks.h"
#include "batched_induction_checks.cuh"
#include "molecular_pcg.cuh"
#include "../water_pair_reuse.h"
#include "water_pair_cache.cuh"

namespace water_full {
thread_local bool nativeCGInitialGuess = false;
constexpr int threads = 128;
constexpr double invsqrtpi = 0.56418958354775628695;

void check(cudaError_t status, const char* context) {
    if (status == cudaSuccess) return;
    // (the runtime keeps the error of this thread until it is read: it is read here, or the next call, which can
    // be a valid one after the caller caught this, finds it at its first kernel launch)
    cudaGetLastError();
    throw std::runtime_error(std::string(context) + ": " + cudaGetErrorString(status));
}

using full_electrostatics::Buffer;

struct TensorPair { double3 r; double radial, iso; int source; };
struct Steps { double r2, next_r2, pap, ep, ei; induction_checks::State convergence; };

// The four periodic indices are distinguished even when H1 and H2 match.
struct DampingTable {
    Buffer<double2> device;
    double classes[4]{};
    bool valid = false;
    unsigned long long uses = 0, builds = 0, fallback = 0;
    ~DampingTable() {
        if (uses || fallback)
            std::fprintf(stderr, "MBX_WATER_DAMPING_TABLE uses=%llu builds=%llu fallbacks=%llu\n", uses, builds, fallback);
    }
};

__global__ void buildDampingTable(const double* factors, double2* table) {
    const int k = threadIdx.x;
    const double product = factors[k / 4] * factors[k % 4];
    if (product > DBL_EPSILON) {
        const double inv = pow(product, -1.0 / 6.0);
        table[k] = make_double2(inv, inv * inv);
    } else {
        // The sign preserves the original strict product threshold.
        table[k] = make_double2(-1.0, 0.0);
    }
}

bool prepareDampingTable(DampingTable& table, const double* factors, int n, const double* deviceFactors) {
    if (n < 4 || n % 4 || std::memcmp(factors, factors + 4, sizeof(double)*(n - 4)) != 0 ||
        !std::all_of(factors, factors + 4, [](double x) { return std::isfinite(x); })) {
        ++table.fallback;
        return false;
    }
    if (!table.valid || std::memcmp(factors, table.classes, sizeof(table.classes)) != 0) {
        table.device.reserve(16);
        buildDampingTable<<<1,16>>>(deviceFactors, table.device.p);
        check(cudaPeekAtLastError(), "water damping table");
        std::memcpy(table.classes, factors, sizeof(table.classes));
        table.valid = true;
        ++table.builds;
    }
    ++table.uses;
    return true;
}

struct Work {
    DampingTable dampingTable;
    induction_streams::Workspace inductionStreams{"water"};
    molecular_pcg::Workspace pcg;
    Buffer<double> xyz, charge, pol, factor, phi, field, physical, rec_field, mu, residual, p, ap, partial;
    full_electrostatics::SiteParameters parameters;
    Buffer<TensorPair> pairs;
    PairCache tensorMemo;
    Buffer<int> neighbor_count;
    Buffer<Steps> steps;
    water_reciprocal::Operator reciprocal;
    pcg_graph::Iteration iterationGraph{"water"};
    void reserve(int n, bool exact) {
        phi.reserve(n); field.reserve(3*n); mu.reserve(3*n); partial.reserve((3*n+threads-1)/threads);
        if (exact) {
            pairs.reserve(size_t(n)*n); neighbor_count.reserve(n); physical.reserve(3*n);
            rec_field.reserve(3*n); residual.reserve(3*n); p.reserve(3*n); ap.reserve(3*n);
        }
        steps.reserve(1);
    }
};

__device__ double gamma_q34(double x, double gamma34) {
    // Regularized upper incomplete gamma. At large x the tail is below FP64 range.
    if (x <= 0.0) return 1.0;
    if (x > 700.0) return 0.0;
    const double a = 0.75;
    const double front = exp(a*log(x) - x) / gamma34;
    if (x < a+1.0) {
        double term=1.0/a, sum=term;
        for(int k=1;k<=128;++k) {
            term *= x/(a+k);
            sum += term;
            if (fabs(term) <= fabs(sum)*DBL_EPSILON) break;
        }
        return 1.0-front*sum;
    }
    double b=x+1-a, d=1.0/b, c=1e300, h=d;
    for(int k=1;k<=200;++k) {
        const double num=k*(a-k);
        b+=2;
        d=num*d+b;
        c=b+num/c;
        if(fabs(d)<1e-300) d=1e-300;
        if(fabs(c)<1e-300) c=1e-300;
        d=1.0/d;
        const double step=c*d;
        h*=step;
        if(fabs(step-1.0)<DBL_EPSILON) break;
    }
    return front*h;
}
__device__ double image(double d,double length) {
    return d-length*floor(d/length+0.5);
}
__device__ double warp_sum(double val) {
    for(int k=16;k>0;k/=2) val += __shfl_down_sync(0xffffffffu,val,k);
    return val;
}
__device__ double block_sum(double val, double* shared) {
    int lane=threadIdx.x%32, w=threadIdx.x/32;
    val=warp_sum(val);
    if(lane==0) shared[w]=val;
    __syncthreads();
    val=threadIdx.x<blockDim.x/32?shared[lane]:0.;
    if(w==0) val=warp_sum(val);
    __syncthreads();
    return val;
}

// One block per receiving site. Ordered tiles compact the dipole tensors on the
// GPU so all later SCF matvecs visit the same neighboring sites in the same order.
template<bool reuseTensors, bool useTable>
__global__ void real_permanent(int n, const double3* xyz, const double* q,
                  const double* factor, double3 lengths, double cutoff2, double alpha,
                  double acc, double gamma34, bool exact, double* phi, double3* field,
                  TensorPair* tensors, int* nrows, double2* memo, const unsigned char* same, const double2* dampingTable) {
    int i=blockIdx.x, tid=threadIdx.x;
    const double3 ri=xyz[i];
    double sumphi=0, x=0,y=0,z=0;
    int used=0;
    __shared__ int count[threads/32];
    __shared__ double scratch[threads/32];
    for(int tile=0;tile<n;tile+=threads) {
        const int j=tile+tid;
        double3 r={0,0,0};
        double r2=0, radial=0, iso=0;
        if(j<n && i!=j) {
            const double3 rj=xyz[j];
            r=make_double3(image(ri.x-rj.x,lengths.x),image(ri.y-rj.y,lengths.y),image(ri.z-rj.z,lengths.z));
            r2=r.x*r.x+r.y*r.y+r.z*r.z;
            // A coincident intermolecular pair has no defined native electrostatic energy.
            // Propagate the singularity through the energy reduction.
            if (r2 == 0.0 && i/4 != j/4) sumphi = CUDART_NAN;
        }
        const bool hit = r2>0 && r2<cutoff2;
        if(hit) {
            const double dist=sqrt(r2), ri1=rsqrt(r2), ri2=ri1*ri1;
            const double arg=alpha*dist;
            const double h=2*invsqrtpi*alpha*exp(-arg*arg);
            double inv_a, inv_a2;
            bool damped;
            if constexpr (useTable) {
                const double2 entry = dampingTable[(i % 4)*4+(j % 4)];
                damped = entry.x >= 0.0;
                inv_a = damped ? entry.x : 0.0;
                inv_a2 = entry.y;
            } else {
                const double fac = factor[i]*factor[j];
                damped = fac > DBL_EPSILON;
                inv_a = damped ? pow(fac,-1.0/6.0) : 0.0;
                inv_a2 = inv_a*inv_a;
            }
            const double arg4=r2*r2*inv_a2*inv_a2;
            const bool intra=(i/4==j/4);
            const double alpha3=alpha*alpha*alpha;
            const double erfc_arg=erfc(arg);
            const double v=(intra?-erf(arg):erfc_arg)*ri1;
            const double damp=(intra||!damped)?0.0:exp(-acc*arg4);
            // Two damped sites that are close: erfc(a) - exp(-u) is 1 - 1 there, over r and r^3 (and r^5 in the
            // tensor below). With (1 - exp(-u)) / u and the Ewald part without its singularity nothing cancels:
            // the forms of mbxRealPermanent in device/kernel_source.cpp. (Not further out: there the two parts
            // are 1/r^3 each and their sum exp(-a^2).)
            const bool contact=damped && arg<1.0;
            double base=v-damp*ri1;
            double radial_field=(base+h)*ri2;
            if(intra) {
                // (-erf(a)/r + h) / r^2 without its difference
                radial_field=-alpha3*full_electrostatics::ewald_first(arg);
            } else if(contact) {
                const double scale_charges=acc*inv_a2*inv_a2;
                const double decay_charges=full_electrostatics::decay(acc*arg4);
                base=scale_charges*r2*dist*decay_charges-erf(arg)*ri1;
                radial_field=scale_charges*dist*decay_charges-alpha3*full_electrostatics::ewald_first(arg);
            }
            const double s0=base+((intra||!damped)?0.0:pow(acc,0.25)*inv_a*gamma34*gamma_q34(acc*arg4,gamma34));
            const double e=q[j]*radial_field;
            sumphi+=q[j]*s0;
            x+=r.x*e; y+=r.y*e; z+=r.z*e;
            if(exact) {
                const size_t key = size_t(i)*n+j;
                if (reuseTensors && same[i] && same[j]) {
                    const double2 saved = memo[key];
                    radial=saved.x;
                    iso=saved.y;
                } else {
                    const double add=intra && ((i%4)==0 || (j%4)==0) ? 0.626 : 0.055;
                    const double u=add*arg4;
                    const double b1=(erfc_arg*ri1+h)*ri2;
                    const double b2=(3*b1+2*alpha*alpha*h)*ri2;
                    iso=b1;
                    radial=b2;
                    if(contact) {
                        // iso and radial of the branch below without the 1/r^3 and 1/r^5 that cancel
                        const double scale_dipoles=add*inv_a2*inv_a2;
                        const double decay_dipoles=full_electrostatics::decay(u);
                        iso=scale_dipoles*dist*decay_dipoles-alpha3*full_electrostatics::ewald_first(arg);
                        radial=scale_dipoles*ri1*(3*decay_dipoles-4*exp(-u))
                               -alpha3*alpha*alpha*full_electrostatics::ewald_second(arg);
                    } else if(damped) {
                        const double decayed=exp(-u)*ri1*ri2;
                        iso=b1-decayed;
                        radial=b2-(3+4*u)*decayed*ri2;
                    }
                    if (reuseTensors) memo[key]=make_double2(radial,iso);
                }
            }
        }
        if(exact) {
            const unsigned mask=__ballot_sync(0xffffffffu,hit);
            int lane=tid%32, w=tid/32;
            if(lane==0) count[w]=__popc(mask);
            __syncthreads();
            int offset=used;
            for(int k=0;k<w;++k) offset+=count[k];
            if(hit) {
                offset+=__popc(mask & ((1u<<lane)-1u));
                tensors[size_t(i)*n+offset]={r,radial,iso,j};
            }
            for(int k=0;k<threads/32;++k) used+=count[k];
            __syncthreads();
        }
    }
    sumphi=block_sum(sumphi,scratch); x=block_sum(x,scratch); y=block_sum(y,scratch); z=block_sum(z,scratch);
    if(!tid) {
        phi[i]+=sumphi-2*invsqrtpi*alpha*q[i];
        field[i].x+=x; field[i].y+=y; field[i].z+=z;
        if(exact) nrows[i]=used;
    }
}

__global__ void initial_mu(int dims,const double* pol,const double* ef,bool exact,bool nativeGuess,double* mu) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i >= dims) return;
    const double p = pol[i/3];
    // Native MBX initializes its symmetrized CG variable at p*E, then uses sqrt(p)*E as its RHS.
    // The initial iterate matters for reproducing the polarization energy at a finite SCF tolerance.
    if (exact) mu[i] = (nativeGuess ? p : sqrt(p)) * ef[i];
    else mu[i] = 0.8 * p * ef[i];
}
__global__ void scale(int dims,const double* pol,const double* v,double* physical) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) physical[i]=sqrt(pol[i/3])*v[i];
}
template<bool realOnly>
__global__ void apply_field(int n, const TensorPair* pairs, const int* counts,
                            const double3* v, const double3* recip, double self,
                            const double* pol,const double3* original,double3* out) {
    const int i=blockIdx.x, t=threadIdx.x;
    double x=0,y=0,z=0;
    for(int k=t;k<counts[i];k+=blockDim.x) {
        const TensorPair cp=pairs[size_t(i)*n+k];
        const double3 u=v[cp.source];
        const double rd=cp.radial*(cp.r.x*u.x+cp.r.y*u.y+cp.r.z*u.z);
        x+=rd*cp.r.x-cp.iso*u.x;
        y+=rd*cp.r.y-cp.iso*u.y;
        z+=rd*cp.r.z-cp.iso*u.z;
    }
    __shared__ double scratch[threads/32];
    x=block_sum(x,scratch); y=block_sum(y,scratch); z=block_sum(z,scratch);
    if(!t) {
        if constexpr(realOnly) {out[i]=make_double3(x,y,z);return;}
        const double sq=sqrt(pol[i]);
        const double3 u=v[i], rec=recip[i], orig=original[i];
        out[i]=make_double3(orig.x-sq*(x+rec.x+self*u.x),orig.y-sq*(y+rec.y+self*u.y),
                            orig.z-sq*(z+rec.z+self*u.z));
    }
}
// Keep the additions and symmetric scaling in the same order as apply_field.
__global__ void combine_field(int n,const double3* real,const double3* recip,const double3* physical,
                              double self,const double* pol,const double3* original,double3* out) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double x=real[i].x,y=real[i].y,z=real[i].z,sq=sqrt(pol[i]);
    const double3 u=physical[i], rec=recip[i], orig=original[i];
    out[i]=make_double3(orig.x-sq*(x+rec.x+self*u.x),orig.y-sq*(y+rec.y+self*u.y),
                        orig.z-sq*(z+rec.z+self*u.z));
}
__global__ void init_residual(int dims,const double* pol,const double* ef,const double* ap,double* r,double* p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) r[i]=p[i]=sqrt(pol[i/3])*ef[i]-ap[i];
}
template<bool batched>
__global__ void update_solution(int dims,Steps* s,const double* p,const double* ap,double* mu,double* r) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims && (!batched || !s->convergence.stopped)) {
        // (a direction without positive curvature gives no step: the residual is then not a number, which the
        // batched checks stop at and the caller refuses; the loop without batches reads the curvature itself)
        const double alpha=s->pap>0.0 ? s->r2/s->pap : CUDART_NAN;
        mu[i]+=alpha*p[i];
        r[i]-=alpha*ap[i];
    }
}
__global__ void update_direction(int dims,const Steps* s,const double* r,double* p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) p[i]=r[i]+(s->next_r2/s->r2)*p[i];
}
__global__ void dot_partial(int n,const double* a,const double* b,double* partial) {
    __shared__ double scratch[threads/32];
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    double val=i<n?a[i]*b[i]:0.;
    val=block_sum(val,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=val;
}
__global__ void finish_dot(int n,const double* partial,double* out) {
    __shared__ double scratch[threads/32];
    double v=0;
    for(int i=threadIdx.x;i<n;i+=blockDim.x) v+=partial[i];
    v=block_sum(v,scratch);
    if(!threadIdx.x) *out=v;
}
void dot(Work& w,int n,const double* a,const double* b,double* out,cudaStream_t stream=nullptr) {
    int blocks=(n+threads-1)/threads;
    dot_partial<<<blocks,threads,0,stream>>>(n,a,b,w.partial.p);
    finish_dot<<<1,threads,0,stream>>>(blocks,w.partial.p,out);
}
__global__ void finish_energy(Steps* s,double coulomb) {
    s->ep*=0.5*coulomb;
    s->ei*=-0.5*coulomb;
}
void matvec(Work& w,int n,double self,const double* v,cudaStream_t mainStream=nullptr) {
    scale<<<(3*n+threads-1)/threads,threads,0,mainStream>>>(3*n,w.pol.p,v,w.physical.p);
    const bool split=mbx_gpu::inductionStreamOverlap;
    auto& streams=w.inductionStreams;
    if(!mainStream) streams.prepare(n,split);
    streams.apply(split,
        [&]{w.reciprocal.apply(nullptr,w.physical.p,nullptr,w.rec_field.p,mainStream);},
        [&](cudaStream_t stream){
            apply_field<true><<<n,threads,0,stream>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                       nullptr,0.,nullptr,nullptr,streams.parts.p);
        },
        [&]{
            combine_field<<<(n+threads-1)/threads,threads,0,mainStream>>>(n,streams.parts.p,(double3*)w.rec_field.p,
                       (double3*)w.physical.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p);
        },
        [&]{
            apply_field<false><<<n,threads,0,mainStream>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                     (double3*)w.rec_field.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p);
        },mainStream);
}
}  // namespace water_full

extern "C" int mbx_gpu_water_set_native_cg(int enabled) noexcept {
    const bool saved = water_full::nativeCGInitialGuess;
    water_full::nativeCGInitialGuess = enabled != 0;
    return saved;
}

extern "C" bool mbx_full_water_reserve_pairs(int sites) {
    return full_electrostatics::workspace<water_full::Work>().pairs.tryReservePairs(sites);
}

extern "C" void mbx_full_water(int nmol,const double* xyz,const double* q,const double* pol,
    const double* polfac,const double* box,const int* mesh,const double* influence,int order,double cutoff,
    double alpha,double acc,double gamma34,double coulomb,double tolerance,int maxiter,int exact,
    double* eperm,double* eind,int* iterations,double* residual) {
    using namespace water_full;
    if(!xyz || !q || !pol || !polfac || !box || !mesh || !influence || !eperm || !eind || !iterations || !residual)
        throw std::invalid_argument("missing bulk-water GPU data");
    if(nmol<=0 || nmol>512 || !(alpha>0) || !(cutoff>0) || !(acc>0) || !(tolerance>0) || maxiter<=0 ||
       !(box[0]>2*cutoff && box[4]>2*cutoff && box[8]>2*cutoff))
        throw std::invalid_argument("unsupported bulk-water GPU parameters");
    // (written so that a value that is not a number is refused as well)
    for(int k:{1,2,3,5,6,7}) if(!(std::abs(box[k])<=1.e-10))
        throw std::invalid_argument("water GPU solver requires an orthorhombic cell");
    // (a coordinate that is not a number has no mesh point: its index would be outside the mesh)
    for(long k=0;k<3L*4*nmol;++k) if(!std::isfinite(xyz[k]))
        throw std::invalid_argument("nonfinite water site coordinate");
    const int n=4*nmol, dims=3*n, blocks=(dims+threads-1)/threads;
    const double lengths[]={box[0],box[4],box[8]};
    Work& w = full_electrostatics::workspace<Work>();
    w.reserve(n,exact!=0);
    w.xyz.upload(xyz,dims);
    w.parameters.update(w.charge,w.pol,w.factor,q,pol,polfac,n);
    w.reciprocal.prepare(n,w.xyz.p,lengths,mesh,order,alpha,influence);
    w.reciprocal.apply(w.charge.p,nullptr,w.phi.p,w.field.p);
    const bool reuseTensors = exact && mbx_gpu::reuseWaterPairTensors &&
        w.tensorMemo.prepare(n,xyz,polfac,lengths,cutoff,alpha);
    const bool useTable = mbx_gpu_get_water_damping_table() &&
        prepareDampingTable(w.dampingTable, polfac, n, w.factor.p);
    auto dispatch = [&](auto reuse, auto table) {
        real_permanent<decltype(reuse)::value,decltype(table)::value><<<n,threads>>>(
            n,(double3*)w.xyz.p,w.charge.p,w.factor.p,make_double3(lengths[0],lengths[1],lengths[2]),
            cutoff*cutoff,alpha,acc,gamma34,exact!=0,w.phi.p,(double3*)w.field.p,w.pairs.p,
            w.neighbor_count.p,reuse ? w.tensorMemo.coefficients.p : nullptr,
            reuse ? w.tensorMemo.reuse.p : nullptr,table ? w.dampingTable.device.p : nullptr);
    };
    if (reuseTensors) {
        if (useTable) dispatch(std::true_type{}, std::true_type{});
        else dispatch(std::true_type{}, std::false_type{});
    } else {
        if (useTable) dispatch(std::false_type{}, std::true_type{});
        else dispatch(std::false_type{}, std::false_type{});
    }
    initial_mu<<<blocks,threads>>>(dims,w.pol.p,w.field.p,exact!=0,nativeCGInitialGuess,w.mu.p);
    Steps* s=w.steps.p;
    *iterations=0; *residual=0;
    if(exact) {
        const double self=(4.0/3.0)*alpha*alpha*alpha*invsqrtpi;
        const bool geometryGuess = mbx_gpu::inductionGeometryGuess;
        if (geometryGuess) {
            if (!mbx_gpu::molecularPCG) throw std::invalid_argument("The molecular dipole guess requires molecular PCG");
            molecular_pcg::molecularGuess<4>(w,n);
        }
        matvec(w,n,self,w.mu.p);
        init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p);
        if (mbx_gpu::molecularPCG) {
            molecular_pcg::solve<4>(w,n,tolerance,self,maxiter,
                [&](const double* v,cudaStream_t stream=nullptr) { matvec(w,n,self,v,stream); },
                [&](const double* a,const double* b,double* result,cudaStream_t stream=nullptr) { dot(w,dims,a,b,result,stream); },
                [&] { init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p); },
                mbx_gpu::batchInductionChecks,iterations,residual,geometryGuess);
        } else if (mbx_gpu::batchInductionChecks) {
            dot(w,dims,w.residual.p,w.residual.p,&s->r2);
            induction_checks::solve(s,tolerance,maxiter,[&] {
                matvec(w,n,self,w.p.p);
                dot(w,dims,w.p.p,w.ap.p,&s->pap);
                update_solution<true><<<blocks,threads>>>(dims,s,w.p.p,w.ap.p,w.mu.p,w.residual.p);
                dot(w,dims,w.residual.p,w.residual.p,&s->next_r2);
                induction_checks::finish<<<1,1>>>(s,tolerance);
                induction_checks::update_direction<<<blocks,threads>>>(dims,&s->convergence,w.residual.p,w.p.p);
            },iterations,residual);
        } else {
            dot(w,dims,w.residual.p,w.residual.p,&s->r2);
            check(cudaMemcpy(residual,&s->r2,sizeof(double),cudaMemcpyDeviceToHost),"initial SCF residual");
            while(*residual>=tolerance && *iterations<=maxiter) {
                matvec(w,n,self,w.p.p);
                dot(w,dims,w.p.p,w.ap.p,&s->pap);
                update_solution<false><<<blocks,threads>>>(dims,s,w.p.p,w.ap.p,w.mu.p,w.residual.p);
                dot(w,dims,w.residual.p,w.residual.p,&s->next_r2);
                // (the residual and the curvature of the step that was taken, in one transfer)
                double step[2];
                static_assert(offsetof(Steps,pap)==offsetof(Steps,next_r2)+sizeof(double),"pap follows next_r2");
                check(cudaMemcpy(step,&s->next_r2,sizeof(step),cudaMemcpyDeviceToHost),"SCF convergence readback");
                // The matrix is positive definite as long as the dipoles are bounded. A direction without
                // positive curvature is the polarization catastrophe of sites that are too close (or a field
                // that is not a number): the same refusal as that of device/mbx_device_electrostatics.cpp.
                if(!std::isfinite(step[1]) || !(step[1]>0.0))
                    throw std::runtime_error("full-water GPU SCF broke down: the dipole matrix is not positive definite");
                *residual=step[0];
                ++*iterations;
                if (*residual<tolerance) break;
                update_direction<<<blocks,threads>>>(dims,s,w.residual.p,w.p.p);
                check(cudaMemcpy(&s->r2,&s->next_r2,sizeof(double),cudaMemcpyDeviceToDevice),"SCF residual update");
            }
        }
        if(!std::isfinite(*residual) || !(*residual<tolerance))
            throw std::runtime_error("full-water GPU SCF failed to converge");
        scale<<<blocks,threads>>>(dims,w.pol.p,w.mu.p,w.physical.p);
    }
    dot(w,n,w.charge.p,w.phi.p,&s->ep);
    dot(w,dims,exact?w.physical.p:w.mu.p,w.field.p,&s->ei);
    finish_energy<<<1,1>>>(s,coulomb);
    // (a kernel above that did not start leaves the energies of an earlier call in its buffers)
    check(cudaGetLastError(),"launch water electrostatic kernels");
    double result[2];
    check(cudaMemcpy(result,&s->ep,sizeof(result),cudaMemcpyDeviceToHost),"water electrostatic energies");
    *eperm=result[0]; *eind=result[1];
    if(!std::isfinite(*eperm) || !std::isfinite(*eind))
        throw std::runtime_error("nonfinite MBX CUDA water energy");
    if (reuseTensors) w.tensorMemo.valid=true;
    if (exact) {
        ++mbx_gpu::completedFullSCFSolves;
        mbx_gpu::completedFullSCFIterations += static_cast<unsigned long long>(*iterations);
        if (mbx_gpu::molecularPCG) ++mbx_gpu::completedMolecularPCGCalls;
    }
    if (exact && mbx_gpu::inductionGeometryGuess) ++molecular_pcg::statistics.geometryGuessCalls;
    mbx_gpu::add_completed_call();
}

extern "C" unsigned long long mbx_gpu_pme_induction_geometry_guess_calls() noexcept {
    return molecular_pcg::statistics.geometryGuessCalls;
}
