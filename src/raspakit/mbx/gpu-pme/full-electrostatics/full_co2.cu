// Energy-only MB-nrg CO2 with supplied rigid-framework potential and field. Units follow
// pinned MBX fields.cpp and electrostatics.cpp. Lengths in Angstrom.
#define MBX_GPU_PME_COMPANION
#include "../guest_pme_cuda.h"
#include "../co2_spline_reuse.h"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <algorithm>
#include <cmath>
#include <cfloat>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <stdexcept>
#include <string>
#include "co2_reciprocal.cuh"
#include "device_workspace.cuh"
#include "periodic_cell_list.cuh"
#include "co2_pair_tensor_cache.cuh"
#include "induction_streams.cuh"
#include "../batched_induction_checks.h"
#include "batched_induction_checks.cuh"
#include "molecular_pcg.cuh"
#include "warm_start.cuh"

namespace co2_full {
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
struct Steps { double r2, next_r2, pap, ep, ext, ei, xr, fieldDot; induction_checks::State convergence; };

static thread_local bool useESP = false;
// Scoped by the RASPA CO2 target. An OFF call never reads or publishes a dipole iterate.
static thread_local bool permanentOnlyRequested = false;
// Only set during a scalar energy request with field diagnostics.
static thread_local double* fieldSplit = nullptr;
static thread_local unsigned long long permanentOnlyCalls = 0;
static thread_local unsigned long long espEvaluations = 0;
static thread_local bool useNativeCgStart = false;
thread_local bool pairTensorReuseRequested = false;
thread_local bool pairPermanentReuseRequested = false;
thread_local bool deviceConvergenceRequested = false;
thread_local bool pcgFusionRequested = false;
thread_local bool dampingTableRequested = false;
thread_local bool bulkElectrostaticsRequested = false;
thread_local bool cellListRequested = false;

struct DampingTable {
    Buffer<double2> device;
    double classes[3]{};
    bool valid = false;
    unsigned long long uses = 0, builds = 0, fallback = 0;
    ~DampingTable() {
        const char* stats = std::getenv("RASPA_MBX_CACHE_STATS");
        if (stats && std::strcmp(stats, "1") == 0 && (uses || fallback))
            std::fprintf(stderr, "MBX_CO2_DAMPING_TABLE uses=%llu builds=%llu fallbacks=%llu\n", uses, builds, fallback);
    }
};

__global__ void buildDampingTable(const double* factors, double2* table) {
    const int k = threadIdx.x;
    if (k >= 9) return;
    const double product = factors[k / 3] * factors[k % 3];
    if (product > DBL_EPSILON) {
        const double inv = pow(product, -1.0 / 6.0);
        table[k] = make_double2(inv, inv * inv);
    } else {
        table[k] = make_double2(-1.0, 0.0);
    }
}

bool prepareDampingTable(DampingTable& table, const double* factors, int n, const double* deviceFactors) {
    if (n < 3 || n % 3 || (n > 3 && std::memcmp(factors, factors + 3, sizeof(double) * (n - 3)) != 0) ||
        !std::all_of(factors, factors + 3, [](double x) { return std::isfinite(x); })) {
        ++table.fallback;
        return false;
    }
    if (!table.valid || std::memcmp(factors, table.classes, sizeof(table.classes)) != 0) {
        table.device.reserve(9);
        buildDampingTable<<<1, 32>>>(deviceFactors, table.device.p);
        check(cudaPeekAtLastError(), "CO2 damping table");
        std::memcpy(table.classes, factors, sizeof(table.classes));
        table.valid = true;
        ++table.builds;
    }
    ++table.uses;
    return true;
}

struct Work {
    periodic_cells::List cellList{"CO2"};
    DampingTable dampingTable;
    PairTensorCache pairTensorCache;
    induction_streams::Workspace inductionStreams{"co2"};
    molecular_pcg::Workspace pcg;
    warm_start::Cache<3> warm;
    Buffer<double> xyz, charge, pol, factor, host_phi, host_field, phi, field, physical, rec_field, mu, residual, p, ap, partial;
    full_electrostatics::SiteParameters parameters;
    Buffer<TensorPair> pairs;
    Buffer<int> neighbor_count;
    Buffer<Steps> steps;
    co2_reciprocal::Operator reciprocal;
    pcg_graph::Iteration iterationGraph{"co2"};
    pcg_graph::Iteration nativeCgGraph{"co2cm590-cg"};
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
struct Cell { double box[9], inv[9]; };

// MBX stores the three lattice vectors consecutively. The cutoff below half
// each face separation makes this fractional-image selection unique in range.
__device__ double3 image(double x, double y, double z, const Cell& cell) {
    const double* h=cell.box;
    const double* a=cell.inv;
    double u=a[0]*x+a[3]*y+a[6]*z;
    double v=a[1]*x+a[4]*y+a[7]*z;
    double w=a[2]*x+a[5]*y+a[8]*z;
    u-=floor(u+0.5); v-=floor(v+0.5); w-=floor(w+0.5);
    return make_double3(h[0]*u+h[3]*v+h[6]*w,h[1]*u+h[4]*v+h[7]*w,h[2]*u+h[5]*v+h[8]*w);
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
template<bool reuseTensors, bool reusePermanent, bool useTable, class Candidates>
__global__ void real_permanent(int n, const double3* xyz, const double* q,
                  const double* factor, Cell cell, const double* host_phi, const double3* host_field,
                  double cutoff2, double alpha,
                  double acc, double gamma34, bool exact, bool esp, double* phi, double3* field,
                  TensorPair* tensors, int* nrows, double2* memo,
                  const unsigned char* unchanged, unsigned long long* hitCounters,
                  double2* permanentWeights, const double2* dampingTable, Candidates cells) {
    int i=blockIdx.x, tid=threadIdx.x;
    const double3 ri=xyz[i];
    double sumphi=0, x=0,y=0,z=0;
    int used=0;
    int memoHits=0;
    __shared__ int count[threads/32];
    __shared__ double scratch[threads/32];
    for(int tile=0;tile<n;tile+=threads) {
        const int j=tile+tid;
        double3 r={0,0,0};
        double r2=0, radial=0, iso=0;
        if(j<n && i!=j && cells.includes(i,j)) {
            const double3 rj=xyz[j];
            r=image(ri.x-rj.x,ri.y-rj.y,ri.z-rj.z,cell);
            r2=r.x*r.x+r.y*r.y+r.z*r.z;
            // A coincident intermolecular pair has no defined native electrostatic energy.
            // Propagate the singularity through the energy reduction.
            if (r2 == 0.0 && i/3 != j/3) sumphi = CUDART_NAN;
        }
        const bool hit = r2>0 && r2<cutoff2;
        if(hit) {
            bool permanentHit = false;
            if constexpr (reusePermanent) permanentHit = unchanged[i] && unchanged[j];
            if (permanentHit) {
                const std::size_t index = size_t(i)*n+j;
                const double2 pair = permanentWeights[index];
                const double e=q[j]*pair.y;
                sumphi+=q[j]*pair.x;
                x+=r.x*e; y+=r.y*e; z+=r.z*e;
                const double2 saved=memo[index];
                radial=saved.x; iso=saved.y;
                if (hitCounters) ++memoHits;
            } else {
                const double dist=sqrt(r2), ri1=rsqrt(r2), ri2=ri1*ri1;
                const double arg=alpha*dist;
                const auto split=esp ? co2_esp::radial(dist,sqrt(cutoff2)) : co2_esp::Radial{};
                const double h=esp ? split.h : 2*invsqrtpi*alpha*exp(-arg*arg);
                double inv_a, inv_a2;
                bool damped;
                if constexpr (useTable) {
                    const double2 entry=dampingTable[(i%3)*3+(j%3)];
                    damped=entry.x>=0.0;
                    inv_a=damped ? entry.x : 0.0;
                    inv_a2=entry.y;
                } else {
                    const double fac=factor[i]*factor[j];
                    // A pair without damping width takes the undamped limit by its own branch. (A stand-in width of
                    // 1e50 gave r^4 1e50 where its fourth power is 1e200: below 1e-11 A the damping came back.)
                    damped=fac>DBL_EPSILON;
                    inv_a=damped?pow(fac,-1.0/6.0):0.0;
                    inv_a2=inv_a*inv_a;
                }
                const double arg4=r2*r2*inv_a2*inv_a2;
                const bool intra=(i/3==j/3);
                const double dipoleDamping=intra ? 0.3 : 0.055;
                const bool espContact=esp && damped && r2 < 1e-6*cutoff2;
                const auto contactTerms=espContact ?
                    co2_esp::dampedContact(sqrt(r2),sqrt(cutoff2),inv_a2,intra?0.0:acc,dipoleDamping) :
                    co2_esp::DampedContact{};
                const double alpha3=alpha*alpha*alpha;
                const double erfc_arg=esp ? 0.0 : erfc(arg);
                const double v=esp ? split.potential-(intra?ri1:0.0) : (intra?-erf(arg):erfc_arg)*ri1;
                const double damp=(intra||!damped)?0.0:exp(-acc*arg4);
                // Two damped sites that are close: erfc(a) - exp(-u) is 1 - 1 there, over r and r^3 (and r^5 in the
                // tensor below). With (1 - exp(-u)) / u and the Ewald part without its singularity nothing cancels:
                // the forms of mbxRealPermanent in device/kernel_source.cpp. (Not further out: there the two parts
                // are 1/r^3 each and their sum exp(-a^2).)
                const bool contact=!esp && damped && arg<1.0;
                double base=v-damp*ri1;
                double radial_field=(base+h)*ri2;
                if (espContact) {
                    base=contactTerms.potential;
                    radial_field=contactTerms.field;
                } else if(intra && !esp) {
                    // (-erf(a)/r + h) / r^2 without its difference
                    radial_field=-alpha3*full_electrostatics::ewald_first(arg);
                } else if(contact) {
                    const double scale_charges=acc*inv_a2*inv_a2;
                    const double decay_charges=full_electrostatics::decay(acc*arg4);
                    base=scale_charges*r2*dist*decay_charges-erf(arg)*ri1;
                    radial_field=scale_charges*dist*decay_charges-alpha3*full_electrostatics::ewald_first(arg);
                }
                const bool skipGamma=useTable && (damp*ri1 <= 0.0625*DBL_EPSILON*fabs(base));
                const double s0=base+((intra||!damped||skipGamma)?0.0:pow(acc,0.25)*inv_a*gamma34*gamma_q34(acc*arg4,gamma34));
                const double e=q[j]*radial_field;
                if constexpr (reusePermanent) permanentWeights[size_t(i)*n+j]=make_double2(s0,radial_field);
                sumphi+=q[j]*s0;
                x+=r.x*e; y+=r.y*e; z+=r.z*e;
                if(exact) {
                    bool tensorHit = false;
                    if constexpr (reuseTensors && !reusePermanent) tensorHit = unchanged[i] && unchanged[j];
                    if (tensorHit) {
                        const double2 saved=memo[size_t(i)*n+j];
                        radial=saved.x;
                        iso=saved.y;
                        if (hitCounters) ++memoHits;
                    } else {
                        const double add=dipoleDamping;
                        const double u=add*arg4;
                        const double b1=((esp?split.potential:erfc_arg*ri1)+h)*ri2;
                        const double b2=(3*b1+(esp?split.b2extra:2*alpha*alpha*h))*ri2;
                        iso=b1;
                        radial=b2;
                        if (espContact) {
                            iso=contactTerms.isotropic;
                            radial=contactTerms.radial;
                        } else if (esp) {
                            const double ex=damped?exp(-u):0.0;
                            iso=b1-ex*ri1*ri2;
                            radial=b2-(3+4*u)*ex*ri1*ri2*ri2;
                        } else if(contact) {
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
                        if constexpr (reuseTensors) memo[size_t(i)*n+j]=make_double2(radial,iso);
                    }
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
    if constexpr (reuseTensors) {
        if (hitCounters) {
            const double hits=block_sum(double(memoHits),scratch);
            if (tid==0) {
                atomicAdd(hitCounters,static_cast<unsigned long long>(hits));
                atomicAdd(hitCounters+1,static_cast<unsigned long long>(used));
            }
        }
    }
    sumphi=block_sum(sumphi,scratch); x=block_sum(x,scratch); y=block_sum(y,scratch); z=block_sum(z,scratch);
    if(!tid) {
        double p_i=sumphi-(esp?co2_esp::chargeSelf/sqrt(cutoff2):2*invsqrtpi*alpha)*q[i];
        if(host_phi) p_i+=host_phi[i];
        phi[i]+=p_i;
        if(host_field) {
            const double3 ext=host_field[i];
            x+=ext.x; y+=ext.y; z+=ext.z;
        }
        field[i].x+=x; field[i].y+=y; field[i].z+=z;
        if(exact) nrows[i]=used;
    }
}

__global__ void initial_mu(int dims,const double* pol,const double* ef,bool exact,double* mu) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    // The exact solve is in the symmetrized basis x = mu/sqrt(pol): its guess without interactions is
    // sqrt(pol)*E. The reference guess is the dipole itself.
    if(i<dims) mu[i]=exact?sqrt(pol[i/3])*ef[i]:0.8*pol[i/3]*ef[i];
}
// Match MBX's initial iterate in its symmetrized CPU conjugate-gradient implementation.
__global__ void initial_mu_native_cg(int dims,const double* pol,const double* field,double* iterate) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) iterate[i]=pol[i/3]*field[i];
}
__global__ void scale(int dims,const double* pol,const double* v,double* physical,const int* active=nullptr,
                      const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active) dims=3*(*active);
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) physical[i]=sqrt(pol[i/3])*v[i];
}
template<bool realOnly>
__global__ void apply_field(int n, const TensorPair* pairs, const int* counts,
                            const double3* v, const double3* recip, double self,
                            const double* pol,const double3* original,double3* out,const int* active=nullptr,
                            const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    const int i=blockIdx.x, t=threadIdx.x;
    // Row pitch follows the current packed neighbor list, including insertion and deletion trials.
    if(active){ n=*active; if(i>=n)return; }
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
                              double self,const double* pol,const double3* original,double3* out,const int* active=nullptr,
                              const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active)n=*active;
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
__global__ void update_solution(int dims,Steps* s,const double* p,const double* ap,double* mu,double* r,
                                const int* active=nullptr) {
    if(active) dims=3*(*active);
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
__global__ void dot_partial(int n,const double* a,const double* b,double* partial,const int* active=nullptr,
                            const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active)n=3*(*active);
    __shared__ double scratch[threads/32];
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    double val=i<n?a[i]*b[i]:0.;
    val=block_sum(val,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=val;
}
__global__ void finish_dot(int n,const double* partial,double* out,const int* active=nullptr,
                           const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active) n=(3*(*active)+threads-1)/threads;
    __shared__ double scratch[threads/32];
    double v=0;
    for(int i=threadIdx.x;i<n;i+=blockDim.x) v+=partial[i];
    v=block_sum(v,scratch);
    if(!threadIdx.x) *out=v;
}
__global__ void combineAndDot(int dims,const double* real,const double* recip,const double* physical,
                              double self,const double* pol,const double* v,double* out,double* partial,
                              const int* active=nullptr,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    if(active) dims=3*(*active);
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    double product=0.;
    if(k<dims) {
        const double result=v[k]-sqrt(pol[k/3])*(real[k]+recip[k]+self*physical[k]);
        out[k]=result;
        product=v[k]*result;
    }
    __shared__ double scratch[threads/32];
    product=block_sum(product,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=product;
}
void dot(Work& w,int n,const double* a,const double* b,double* out,cudaStream_t stream=nullptr,
         const int* stopped=nullptr) {
    const int* active=stream ? w.pcg.graphCount : nullptr;
    const int extent=active ? 3*w.pcg.graphSites : n;
    int blocks=(extent+threads-1)/threads;
    if(!(pcgFusionRequested && mbx_gpu::molecularPCG && mbx_gpu::inductionStreamOverlap && a==w.p.p && b==w.ap.p))
        dot_partial<<<blocks,threads,0,stream>>>(extent,a,b,w.partial.p,active,stopped);
    finish_dot<<<1,threads,0,stream>>>(blocks,w.partial.p,out,mbx_gpu::molecularPCG ? nullptr : active,stopped);
}
__global__ void finish_energy(Steps* s,double coulomb,bool hasExternal) {
    s->ep*=0.5*coulomb;
    s->ext=hasExternal ? 0.5*coulomb*s->ext : 0.0;
    s->ei*=-0.5*coulomb;
}
void matvec(Work& w,int n,double self,const double* v,cudaStream_t mainStream=nullptr,const int* stopped=nullptr) {
    const int* active=mainStream ? w.pcg.graphCount : nullptr;
    const int extent=active ? w.pcg.graphSites : n;
    scale<<<(3*extent+threads-1)/threads,threads,0,mainStream>>>(3*extent,w.pol.p,v,w.physical.p,active,stopped);
    const bool split=mbx_gpu::inductionStreamOverlap;
    const bool fuse=pcgFusionRequested && mbx_gpu::molecularPCG;
    auto& streams=w.inductionStreams;
    if(!mainStream) streams.prepare(n,split);
    streams.apply(split,
        [&]{w.reciprocal.apply(nullptr,w.physical.p,nullptr,w.rec_field.p,mainStream,extent,active);},
        [&](cudaStream_t stream){
            apply_field<true><<<extent,threads,0,stream>>>(extent,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                       nullptr,0.,nullptr,nullptr,streams.parts.p,active,stopped);
        },
        [&]{
            if(fuse && v==w.p.p) {
                combineAndDot<<<(3*extent+threads-1)/threads,threads,0,mainStream>>>(3*extent,
                    (const double*)streams.parts.p,w.rec_field.p,w.physical.p,self,w.pol.p,v,w.ap.p,w.partial.p,
                    active,stopped);
                return;
            }
            combine_field<<<(extent+threads-1)/threads,threads,0,mainStream>>>(extent,streams.parts.p,(double3*)w.rec_field.p,
                       (double3*)w.physical.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,active,stopped);
        },
        [&]{
            apply_field<false><<<extent,threads,0,mainStream>>>(extent,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                     (double3*)w.rec_field.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,active,stopped);
        },mainStream,fuse && split);
}
// Only capture the native CG work before the next convergence decision. The original
// solver still reads the same FP64 residual and applies its original direction update.
template<bool batched>
void native_cg_update(Work& w,int n,double self,cudaStream_t stream) {
    Steps* s=w.steps.p;
    const int* active=stream ? w.pcg.graphCount : nullptr;
    const int dims=3*(active ? w.pcg.graphSites : n);
    const int blocks=(dims+threads-1)/threads;
    matvec(w,n,self,w.p.p,stream);
    dot(w,3*n,w.p.p,w.ap.p,&s->pap,stream);
    update_solution<batched><<<blocks,threads,0,stream>>>(dims,s,w.p.p,w.ap.p,w.mu.p,w.residual.p,active);
    dot(w,3*n,w.residual.p,w.residual.p,&s->next_r2,stream);
}

template<bool batched>
bool prepare_native_cg_graph(Work& w,int n,double self,double tolerance) {
    if(!pcg_graph::requested() || w.inductionStreams.detailedProfiling()) return false;
    const bool split=mbx_gpu::inductionStreamOverlap;
    const int capacity=w.pcg.graphCount ? w.pcg.graphSites : n;
    // Keep the two update_solution variants distinct when switching batching in-process.
    const void* convergence=batched ? &w.steps.p->convergence : nullptr;
    const pcg_graph::Key key{capacity,split,self,tolerance,w.reciprocal.graphGeneration,
        {w.pol.p,w.physical.p,w.rec_field.p,w.pairs.p,w.neighbor_count.p,
         split ? w.inductionStreams.parts.p : nullptr,w.p.p,w.ap.p,w.mu.p,w.residual.p,w.partial.p,
         w.steps.p,w.pcg.graphCount,convergence}};
    return w.nativeCgGraph.prepare(key,w.reciprocal,[&](cudaStream_t stream){
        native_cg_update<batched>(w,n,self,stream);
    });
}

template<bool batched>
void run_native_cg_update(Work& w,int n,double self,bool graphReady) {
    if(!graphReady) {
        native_cg_update<batched>(w,n,self,nullptr);
        return;
    }
    w.nativeCgGraph.launch(mbx_gpu::inductionStreamOverlap);
    w.inductionStreams.countGraphReplay(mbx_gpu::inductionStreamOverlap);
}
}  // namespace co2_full

#include "framework_field.cuh"

extern "C" double* mbx_gpu_co2_exchange_field_split(double* output) noexcept {
    double* previous = co2_full::fieldSplit;
    co2_full::fieldSplit = output;
    return previous;
}

extern "C" int mbx_gpu_co2_set_permanent_only(int enabled) noexcept {
    const int previous = co2_full::permanentOnlyRequested ? 1 : 0;
    co2_full::permanentOnlyRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_get_permanent_only() noexcept {
    return co2_full::permanentOnlyRequested ? 1 : 0;
}

extern "C" unsigned long long mbx_gpu_co2_permanent_only_calls() noexcept {
    return co2_full::permanentOnlyCalls;
}

extern "C" int mbx_gpu_co2_set_permanent_pair_reuse(int enabled) noexcept {
    const int previous=co2_full::pairPermanentReuseRequested;
    co2_full::pairPermanentReuseRequested=enabled!=0;
    return previous;
}

extern "C" int mbx_gpu_co2_set_pair_tensor_reuse(int enabled) noexcept {
    const int previous = co2_full::pairTensorReuseRequested ? 1 : 0;
    co2_full::pairTensorReuseRequested = enabled != 0;
    return previous;
}

extern "C" bool mbx_full_co2_reserve_pairs(int sites) {
    if (co2_full::permanentOnlyRequested) return sites > 0;
    return full_electrostatics::workspace<co2_full::Work>().pairs.tryReservePairs(sites);
}

extern "C" void mbx_full_co2(int nmol,const double* xyz,const double* q,const double* pol,
    const double* polfac,const double* box,const double* inverse,const double* host_phi,const double* host_field,
    const int* mesh,const double* influence,int order,double cutoff,
    double alpha,double acc,double gamma34,double coulomb,double tolerance,int maxiter,int exact,
    double* eperm,double* eperm_ext,double* eind,int* iterations,double* residual) {
    using namespace co2_full;
    auto* framework = (!host_phi && !host_field) ? mbx_gpu_framework_field_active() : nullptr;
    const bool bulkNoHost = !framework && !host_phi && !host_field && bulkElectrostaticsRequested;
    if(nmol<=0 || nmol>(INT_MAX-threads)/9 || !(alpha>0) || !(cutoff>0) || !(acc>0) ||
       !(tolerance>0) || maxiter<=0 || !box || !inverse || (!framework && !bulkNoHost && (!host_phi || !host_field)))
        throw std::invalid_argument("invalid CO2 electrostatic parameters or missing framework fields");
    if(!xyz || !q || !pol || !polfac || !mesh || !influence || !eperm || !eperm_ext || !eind || !iterations || !residual)
        throw std::invalid_argument("missing CO2 GPU data");
    // (a coordinate that is not a number has no mesh point: its index would be outside the mesh)
    double maxCoordinate=0.0;
    for(long k=0;k<3L*3*nmol;++k) {
        if(!std::isfinite(xyz[k])) throw std::invalid_argument("nonfinite CO2 site coordinate");
        if(cellListRequested) maxCoordinate=std::max(maxCoordinate,std::abs(xyz[k]));
    }
    Cell cell;
    std::copy_n(box,9,cell.box);
    std::copy_n(inverse,9,cell.inv);
    for(int k=0;k<3;++k) {
        const double inverse_height=std::sqrt(inverse[k]*inverse[k]+inverse[k+3]*inverse[k+3]+inverse[k+6]*inverse[k+6]);
        if(!(inverse_height>0 && 2*cutoff*inverse_height<1))
            throw std::invalid_argument("CO2 real-space cutoff reaches half a cell face separation");
    }
    const int n=3*nmol, dims=3*n, blocks=(dims+threads-1)/threads;
    Work& w = full_electrostatics::workspace<Work>();
    // Reuse the existing charge-only real-space path. The separate damping factors,
    // charge mesh, exclusions and external-field contribution remain unchanged.
    const bool permanentOnly = permanentOnlyRequested;
    if (permanentOnly) {
        exact = 0;
        mbx_gpu::lastTrialPCG = {};
    }
    // Only the exact solve runs a conjugate gradient, so only it can lack its native start. Asked of every call
    // with dipoles, this also refused the estimate without a solve (exact = 0), which has no iteration at all.
    // (the permanent-only evaluation has set exact to 0 above)
    if(exact && !mbx_gpu::molecularPCG && !useNativeCgStart && (useESP || pcg_graph::requested()))
        throw std::invalid_argument("CO2 ESP/Graph with unpreconditioned CG requires the native MBX CG start");
    int capacity=n;
    w.pcg.graphCount=nullptr;
    if(exact && (mbx_gpu::molecularPCG || useNativeCgStart) && pcg_graph::requested() && pcg_graph::reuseRequested() &&
       !w.inductionStreams.detailedProfiling() && n<=(INT_MAX-threads)/3-96) {
        // All molecule populations in the bucket use one graph. Inactive sites never take part in a sum.
        constexpr int bucket=3*32;
        const int padded=((n+bucket-1)/bucket)*bucket;
        if(w.pairs.tryReservePairs(padded)){
            capacity=padded;
            w.pcg.graphSites=padded;
            if(w.pcg.uploadedSites!=n){
                w.pcg.activeCount.upload(&n,1);
                w.pcg.uploadedSites=n;
            }
            w.pcg.graphCount=w.pcg.activeCount.p;
            if(mbx_gpu::molecularPCG) w.pcg.reserve(3*padded,9);
            w.inductionStreams.prepare(padded,mbx_gpu::inductionStreamOverlap);
            if(w.pol.capacity<static_cast<size_t>(padded)){
                w.pol.reserve(padded);
                w.parameters.polarizabilities.valid=false;
            }
        }
    }
    w.reserve(capacity,exact!=0);
    w.xyz.upload(xyz,dims);
    w.parameters.update(w.charge,w.pol,w.factor,q,pol,polfac,n);
    const bool esp=useESP;
    if(esp && !framework) throw std::runtime_error("CO2 ESP requires explicit rigid-framework charge sources");
    if(esp) w.reciprocal.prepare(n,w.xyz.p,box,mesh,order,alpha,influence,mbx_gpu::co2SplineReuseEnabled(),
                                 w.pcg.graphCount ? capacity : 0,cutoff);
    const double *device_phi = nullptr, *device_field = nullptr;
    if (esp) {
        framework->evaluateESP(n,reinterpret_cast<const double3*>(w.xyz.p),box,mesh,cutoff,influence,device_phi,device_field);
    } else if (framework) {
        framework->evaluate(n, reinterpret_cast<const double3*>(w.xyz.p), box, mesh, order, alpha, cutoff,
                            device_phi, device_field);
    } else if (!bulkNoHost) {
        w.host_phi.upload(host_phi,n); w.host_field.upload(host_field,dims);
        device_phi=w.host_phi.p; device_field=w.host_field.p;
    }
    if(!esp) w.reciprocal.prepare(n,w.xyz.p,box,mesh,order,alpha,influence,mbx_gpu::co2SplineReuseEnabled(),w.pcg.graphCount ? capacity : 0);
    w.reciprocal.apply(w.charge.p,nullptr,w.phi.p,w.field.p);
    const bool reuseTensors = exact && pairTensorReuseRequested && useNativeCgStart && !mbx_gpu::molecularPCG &&
        w.pairTensorCache.prepare(n,xyz,polfac,box,inverse,cutoff,alpha,esp,pairPermanentReuseRequested,acc,gamma34);
    const bool useTable = dampingTableRequested && prepareDampingTable(w.dampingTable, polfac, n, w.factor.p);
    periodic_cells::View cells{};
    if (cellListRequested)
        cells=w.cellList.prepare(n,reinterpret_cast<const double3*>(w.xyz.p),inverse,cutoff,maxCoordinate);
    auto launchReal = [&](auto reuse, auto permanent, auto table, auto candidates) {
        real_permanent<decltype(reuse)::value,decltype(permanent)::value,decltype(table)::value><<<n,threads>>>(
            n,(double3*)w.xyz.p,w.charge.p,w.factor.p,cell,device_phi,reinterpret_cast<const double3*>(device_field),
            cutoff*cutoff,alpha,acc,gamma34,reuse ? true : (exact!=0),esp,w.phi.p,(double3*)w.field.p,
            w.pairs.p,w.neighbor_count.p,reuse ? w.pairTensorCache.coefficients.p : nullptr,
            reuse ? w.pairTensorCache.unchanged.p : nullptr,reuse ? w.pairTensorCache.hitCounters.p : nullptr,
            permanent ? w.pairTensorCache.permanentWeights.p : nullptr,table ? w.dampingTable.device.p : nullptr,candidates);
    };
    auto dispatchReal = [&](auto reuse, auto permanent) {
        auto dispatchCells = [&](auto table) {
            if (cells.siteBins) launchReal(reuse, permanent, table, cells);
            else launchReal(reuse, permanent, table, periodic_cells::Dense{});
        };
        if (useTable) dispatchCells(std::true_type{});
        else dispatchCells(std::false_type{});
    };
    if (reuseTensors && w.pairTensorCache.permanentActive) dispatchReal(std::true_type{}, std::true_type{});
    else if (reuseTensors) dispatchReal(std::true_type{}, std::false_type{});
    else dispatchReal(std::false_type{}, std::false_type{});
    if (permanentOnly) {
        // phi contains the framework potential once. MBX reports the other
        // half of the guest-framework cross term separately in Eperm_ext.
        Steps* s = w.steps.p;
        dot(w,n,w.charge.p,w.phi.p,&s->ep);
        if (device_phi) dot(w,n,w.charge.p,device_phi,&s->ext);
        check(cudaGetLastError(),"launch permanent CO2 electrostatic kernels");
        static_assert(offsetof(Steps,ext)==offsetof(Steps,ep)+sizeof(double));
        double result[2]{};
        check(cudaMemcpy(result,&s->ep,(device_phi ? 2 : 1)*sizeof(double),cudaMemcpyDeviceToHost),
              "permanent CO2 electrostatic energies");
        *eperm = result[0]*(0.5*coulomb);
        *eperm_ext = result[1]*(0.5*coulomb);
        *eind = 0.0;
        *iterations = 0;
        *residual = 0.0;
        if (!std::isfinite(*eperm) || !std::isfinite(*eperm_ext))
            throw std::runtime_error("nonfinite permanent MBX CUDA CO2 energy");
        ++permanentOnlyCalls;
        mbx_gpu::add_completed_call();
        if (esp) ++espEvaluations;
        return;
    }
    // The native MBX CG initial iterate matters at a finite dipole tolerance.
    // Do not enable the model-specific graph or tensor paths here.
    if(exact && !mbx_gpu::molecularPCG) {
        static thread_local bool reported=false;
        if(!reported) {
            std::fprintf(stderr,"MBX GPU exact CO2 CG native initial iterate active\n");
            reported=true;
        }
        initial_mu_native_cg<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.mu.p);
    } else {
    initial_mu<<<blocks,threads>>>(dims,w.pol.p,w.field.p,exact!=0,w.mu.p);
    }
    Steps* s=w.steps.p;
    *iterations=0; *residual=0;
    // The accepted-state key applies to the exact molecular-PCG solve only.
    const MBXWarmStartKey* warmKey=exact && mbx_gpu::molecularPCG ? warm_start::active : nullptr;
    const bool warm=warmKey && warmKey->owner && warmKey->molecules==nmol;
    if(exact) {
        const double self=esp ? co2_esp::dipoleSelf/(cutoff*cutoff*cutoff) : (4.0/3.0)*alpha*alpha*alpha*invsqrtpi;
        bool factorReady=false;
        if(warm) {
            w.warm.begin(*warmKey,nmol,warm_start::cellKey(box,cutoff,esp ? -1.0/cutoff : alpha,acc,gamma34),mesh,
                         w.mu.p);
            if(w.warm.hit && warmKey->added>=0 && warmKey->added<nmol) {
                molecular_pcg::factorMolecules<3>(w,n);
                factorReady=true;
                w.warm.predictMolecule(warmKey->added,nmol,w.pairs.p,w.neighbor_count.p,w.pol.p,w.field.p,
                                       w.pcg.inverse.p,w.mu.p);
            }
        }
        matvec(w,n,self,w.mu.p);
        init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p);
        if (mbx_gpu::molecularPCG) {
            molecular_pcg::solve<3>(w,n,tolerance,self,maxiter,
                [&](const double* v,cudaStream_t stream=nullptr,const int* stopped=nullptr) { matvec(w,n,self,v,stream,stopped); },
                [&](const double* a,const double* b,double* result,cudaStream_t stream=nullptr,const int* stopped=nullptr) {
                    dot(w,dims,a,b,result,stream,stopped);
                },
                [&] { init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p); },
                mbx_gpu::batchInductionChecks,iterations,residual,factorReady,deviceConvergenceRequested,
                pcgFusionRequested,pcgFusionRequested && mbx_gpu::inductionStreamOverlap);
        } else if (mbx_gpu::batchInductionChecks) {
            dot(w,dims,w.residual.p,w.residual.p,&s->r2);
            const bool graphReady=prepare_native_cg_graph<true>(w,n,self,tolerance);
            induction_checks::solve(s,tolerance,maxiter,[&] {
                run_native_cg_update<true>(w,n,self,graphReady);
                induction_checks::finish<<<1,1>>>(s,tolerance);
                induction_checks::update_direction<<<blocks,threads>>>(dims,&s->convergence,w.residual.p,w.p.p);
            },iterations,residual);
        } else {
            dot(w,dims,w.residual.p,w.residual.p,&s->r2);
            check(cudaMemcpy(residual,&s->r2,sizeof(double),cudaMemcpyDeviceToHost),"initial SCF residual");
            const bool graphReady=(*residual>=tolerance) && prepare_native_cg_graph<false>(w,n,self,tolerance);
            while(*residual>=tolerance && *iterations<=maxiter) {
                run_native_cg_update<false>(w,n,self,graphReady);
                // (the residual and the curvature of the step that was taken, in one transfer)
                double step[2];
                static_assert(offsetof(Steps,pap)==offsetof(Steps,next_r2)+sizeof(double),"pap follows next_r2");
                check(cudaMemcpy(step,&s->next_r2,sizeof(step),cudaMemcpyDeviceToHost),"SCF convergence readback");
                // The matrix is positive definite as long as the dipoles are bounded. A direction without
                // positive curvature is the polarization catastrophe of sites that are too close (or a field
                // that is not a number): the same refusal as that of device/mbx_device_electrostatics.cpp.
                if(!std::isfinite(step[1]) || !(step[1]>0.0))
                    throw std::runtime_error("full-CO2 GPU SCF broke down: the dipole matrix is not positive definite");
                *residual=step[0];
                if(graphReady) w.nativeCgGraph.poll();
                ++*iterations;
                if (*residual<tolerance) break;
                update_direction<<<blocks,threads>>>(dims,s,w.residual.p,w.p.p);
                check(cudaMemcpy(&s->r2,&s->next_r2,sizeof(double),cudaMemcpyDeviceToDevice),"SCF residual update");
            }
        }
        if(!std::isfinite(*residual) || !(*residual<tolerance))
            throw std::runtime_error("full-CO2 GPU SCF failed to converge");
        if(warm) w.warm.save(dims,w.mu.p);
        scale<<<blocks,threads>>>(dims,w.pol.p,w.mu.p,w.physical.p);
    }
    dot(w,n,w.charge.p,w.phi.p,&s->ep);
    if(device_phi) dot(w,n,w.charge.p,device_phi,&s->ext);
    dot(w,dims,exact?w.physical.p:w.mu.p,w.field.p,&s->ei);
    // For x=mu/sqrt(alpha), b=sqrt(alpha)*E and the true residual r=b-Ax,
    // F(x)=x^T A x/2-x^T b = -x^T b/2 - x^T r/2. The PCG exit
    // has already applied the full periodic operator to this iterate.
    const bool trialPCG=exact && mbx_gpu::molecularPCG &&
                        (mbx_gpu::fp32DefectCorrection || mbx_gpu::hylleraasEnergy);
    const bool variational=trialPCG && mbx_gpu::hylleraasEnergy;
    if(variational) dot(w,dims,w.mu.p,w.residual.p,&s->xr);
    // Reuse the converged physical dipoles and the original external field on device.
    // Append the dot product to the same small transfer as the scalar energies.
    const bool split = fieldSplit && device_field;
    if(split) dot(w,dims,exact?w.physical.p:w.mu.p,device_field,variational?&s->fieldDot:&s->xr);
    finish_energy<<<1,1>>>(s,coulomb,device_phi!=nullptr);
    // (a kernel above that did not start leaves the energies of an earlier call in its buffers)
    check(cudaGetLastError(),"launch CO2 electrostatic kernels");
    static_assert(offsetof(Steps,xr)==offsetof(Steps,ep)+3*sizeof(double));
    static_assert(offsetof(Steps,fieldDot)==offsetof(Steps,ep)+4*sizeof(double));
    double result[5];
    check(cudaMemcpy(result,&s->ep,(3+int(variational)+int(split))*sizeof(double),cudaMemcpyDeviceToHost),
          "CO2 electrostatic energies");
    *eperm=result[0]; *eperm_ext=result[1]; *eind=result[2];
    if(trialPCG) {
        const double correction=variational ? -0.5*coulomb*result[3] : 0.0;
        *eind+=correction;
        const auto& dc=molecular_pcg::lastDefect;
        mbx_gpu::lastTrialPCG={dc.innerSteps,dc.corrections,dc.fallbacks,*residual,correction,true};
    }
    if(!std::isfinite(*eperm) || !std::isfinite(*eperm_ext) || !std::isfinite(*eind))
        throw std::runtime_error("nonfinite MBX CUDA CO2 energy");
    if (exact) {
        ++mbx_gpu::completedFullSCFSolves;
        mbx_gpu::completedFullSCFIterations += static_cast<unsigned long long>(*iterations);
        if (mbx_gpu::molecularPCG) ++mbx_gpu::completedMolecularPCGCalls;
    }
    if(split) {
        fieldSplit[0] = -0.5*coulomb*result[variational ? 4 : 3];
        fieldSplit[1] = variational ? -0.5*coulomb*result[3] : 0.0;
        if(!std::isfinite(fieldSplit[0]) || !std::isfinite(fieldSplit[1]))
            throw std::runtime_error("Nonfinite CO2 induction field components");
    }
    if (warm) w.warm.commit();
    if (reuseTensors) w.pairTensorCache.valid = true;
    mbx_gpu::add_completed_call();
    if (esp) ++espEvaluations;
}

extern "C" int mbx_gpu_set_co2_real_space_cell_list(int enabled) noexcept {
    const bool previous = co2_full::cellListRequested;
    co2_full::cellListRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_set_co2_esp(int enabled) noexcept {
    const bool previous = co2_full::useESP;
    co2_full::useESP = enabled != 0;
    return previous;
}

extern "C" unsigned long long mbx_gpu_co2_esp_evaluations() noexcept {
    return co2_full::espEvaluations;
}

extern "C" int mbx_gpu_co2_set_native_cg(int enabled) noexcept {
    const bool previous = co2_full::useNativeCgStart;
    co2_full::useNativeCgStart = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_set_device_convergence(int enabled) noexcept {
    const int previous = co2_full::deviceConvergenceRequested ? 1 : 0;
    co2_full::deviceConvergenceRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_set_pcg_fusion(int enabled) noexcept {
    const int previous = co2_full::pcgFusionRequested ? 1 : 0;
    co2_full::pcgFusionRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_set_damping_table(int enabled) noexcept {
    const int previous = co2_full::dampingTableRequested ? 1 : 0;
    co2_full::dampingTableRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_set_bulk_electrostatics(int enabled) noexcept {
    const int previous = co2_full::bulkElectrostaticsRequested ? 1 : 0;
    co2_full::bulkElectrostaticsRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_co2_get_bulk_electrostatics() noexcept {
    return co2_full::bulkElectrostaticsRequested ? 1 : 0;
}
