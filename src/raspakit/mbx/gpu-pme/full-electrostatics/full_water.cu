// Energy-only, periodic MB-pol water. Model and units follow the
// pinned MBX fields.cpp and electrostatics.cpp. Lengths in Angstrom.
#define MBX_GPU_PME_COMPANION
#include "../water_solve_request.h"
#include "../guest_pme_cuda.h"
#include "../framework_field_cuda.h"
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
#include "periodic_cell_list.cuh"
#include "water_cell_list.cuh"
#include "induction_streams.cuh"
#include "../batched_induction_checks.h"
#include "batched_induction_checks.cuh"
#include "molecular_pcg.cuh"
#include "warm_start.cuh"
#include "../water_pair_reuse.h"
#include "water_pair_cache.cuh"

extern "C" const MBXWarmStartKey* mbx_gpu_exchange_warm_start(const MBXWarmStartKey* key) noexcept {
    const auto* saved=warm_start::active;
    warm_start::active=key;
    return saved;
}
extern "C" void mbx_gpu_warm_start_counters(unsigned long long* warm,unsigned long long* cold,
                                            unsigned long long* predicted) noexcept {
    if(warm) *warm=warm_start::statistics.warm;
    if(cold) *cold=warm_start::statistics.cold;
    if(predicted) *predicted=warm_start::statistics.predicted;
}

namespace water_full {
thread_local const WaterSolveRequest* activeRequest=nullptr;
extern "C" const WaterSolveRequest* mbx_exchange_water_request(const WaterSolveRequest* next) noexcept {
    auto saved=activeRequest;
    activeRequest=next;
    return saved;
}
thread_local unsigned accelerationModes=0;
extern "C" unsigned mbx_water_current_modes() noexcept { return accelerationModes; }
extern "C" unsigned mbx_water_path_capabilities() noexcept {
    unsigned value=WaterPMEFirst|WaterPolarizableSitesOnly|WaterConcurrentPIP|WaterPCGFusion|
                   WaterDimerWarps|WaterIncrementalField|WaterESP|WaterPermanentOverlap|
                   WaterNeighborPCG|WaterMixedGuess|WaterESPGuess|WaterResidentSites;
#if CUDART_VERSION >= 12040
    value|=WaterConditionalGraph;
#endif
#ifdef RASPA_WATER_CUFFTDX
    value|=WaterCuFFTDx;
#endif
    return value;
}
struct PathStats {
    unsigned long long pmeFirst{},active{},fusion{},retained{},fresh{};
    unsigned long long fullESP{},fullESPDirect{},espStencil{};
    unsigned long long conditional{},overlap{},neighbor{},dx{},esp{},mixed{};
    int lastMesh[3]{};
    ~PathStats() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if(flag && !std::strcmp(flag,"1") && (conditional || overlap || neighbor || dx || mixed || esp))
            std::fprintf(stderr,"MBX_WATER_EXTENSIONS conditional=%llu permanent_overlap=%llu neighbor_pcg=%llu "
                         "dx=%llu esp_guess=%llu mixed_guess=%llu\n",conditional,overlap,neighbor,dx,esp,mixed);
        if(flag && !std::strcmp(flag,"1") && (fullESP || fullESPDirect))
            std::fprintf(stderr,"MBX_WATER_ESP full=%llu direct=%llu pressure=%llu mesh=%dx%dx%d\n",
                         fullESP,fullESPDirect,espStencil,lastMesh[0],lastMesh[1],lastMesh[2]);
        if(flag && !std::strcmp(flag,"1"))
            std::fprintf(stderr,"MBX_WATER_PATHS first=%llu active=%llu fusion=%llu field_reuse=%llu field_build=%llu\n",
                         pmeFirst,active,fusion,retained,fresh);
    }
};
inline thread_local PathStats pathStats;
extern "C" unsigned long long mbx_water_esp_evaluations() noexcept {
    return pathStats.fullESP+pathStats.fullESPDirect;
}
extern "C" unsigned mbx_exchange_water_acceleration(unsigned modes) noexcept {
    const auto old=accelerationModes;
    accelerationModes=modes;
    return old;
}
thread_local bool nativeCGInitialGuess = false;
thread_local bool cellListRequested = false;
thread_local double* saveChargePotential = nullptr;
// Set by the periodic-water derivative path. The gather is bitwise identical.
#define MBX_HAS_WATER_DERIVATIVE_FAST_GATHER 1
thread_local bool derivativeFastGather = false;
extern "C" void mbx_set_water_derivative_fast_gather(int enable) noexcept { derivativeFastGather = enable != 0; }
constexpr int threads = 128;
// Four electrostatic sites per water, each with three components. The
// largest launch rounds that component count up to a whole block.
constexpr bool validPopulation(int nmol) {
    return nmol > 0 && nmol <= (INT_MAX-threads)/12;
}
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
struct Steps { double r2, next_r2, pap, ep, ei, ext, xr; induction_checks::State convergence; };

// The four periodic indices are distinguished even when H1 and H2 match.
struct DampingTable {
    Buffer<double2> device;
    double classes[4]{};
    bool valid = false;
    unsigned long long uses = 0, builds = 0, fallback = 0;
    // (the counts are a diagnostic, asked for with RASPA_MBX_CACHE_STATS=1 as the other counters of this file and
    // the table of CO2 are: every run that had used the table ended with this line on its standard error)
    ~DampingTable() {
        const char* flag = std::getenv("RASPA_MBX_CACHE_STATS");
        if (flag && !std::strcmp(flag, "1") && (uses || fallback))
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
    // (one molecule has no second one to compare with: the comparison of no bytes was still handed the pointer
    // one past the end of the factors, as the same test for CO2 does not)
    if (n < 4 || n % 4 || (n > 4 && std::memcmp(factors, factors + 4, sizeof(double)*(n - 4)) != 0) ||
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

#include "water_trial_induction.cuh"

__device__ double image(double,double);
#include "water_clean_rows.cuh"
// The reciprocal operator copies the influence function on preparation.
struct WaterESPGrid {
    int dims[3]{water_esp::meshSize,water_esp::meshSize,water_esp::meshSize};
    double tableKey[4]{};
    std::vector<double> weights;
    void prepare(int n, const double* xyz, const double* cell, double cutoff,
                 water_reciprocal::Operator& target) {
        if(weights.empty() || tableKey[0]!=cell[0] || tableKey[1]!=cell[1] ||
           tableKey[2]!=cell[2] || tableKey[3]!=cutoff) {
            double inverse[9]{};
            for(int i=0;i<3;++i) {
                // Avoid folding the nonzero support onto the Nyquist plane.
                if(!(cell[i]>0 && water_esp::splitC*cell[i] < water_esp::pi*cutoff*dims[i]))
                    throw std::invalid_argument("MBXGPUWaterESP requires a smaller cell or a larger real-space cutoff");
                inverse[i*4]=1./cell[i];
            }
            auto next=water_esp::influence(dims,inverse,cell[0]*cell[1]*cell[2],cutoff);
            weights.swap(next);
            for(int i=0;i<3;++i) tableKey[i]=cell[i];
            tableKey[3]=cutoff;
        }
        target.prepare(n,xyz,cell,dims,water_esp::windowSize,1./cutoff,weights.data(),true);
    }
};
#include "permanent_streams.cuh"
#include "water_predictor.cuh"
struct Work {
    WaterESPGrid espGrid;
    Predictor predictor;
    PermanentStreams permanentStreams;
    water_cells::List bulkCells;
    periodic_cells::List frameworkCells{"WATER_FRAMEWORK"};
    molecular_pcg::NeighborPCG neighborPCG;
    molecular_pcg::ConditionalPCG conditional;
    FieldCache fields;
    unsigned paths{};
    GeometryCache siteCache;
    warm_start::Cache<4> warm;
    DampingTable dampingTable;
    induction_streams::Workspace inductionStreams{"water"};
    molecular_pcg::Workspace pcg;
    Buffer<double> xyz, charge, pol, factor, phi, field, physical, rec_field, mu, residual, p, ap, partial;
    Buffer<double> host_phi, host_field;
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
            const size_t prevRecCap = rec_field.capacity;
            rec_field.reserve(3*n);
            if (rec_field.capacity > prevRecCap)
                check(cudaMemset(rec_field.p,0,rec_field.capacity*sizeof(double)),"zero water reciprocal field");
            residual.reserve(3*n); p.reserve(3*n); ap.reserve(3*n);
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

struct FrameworkCell {
    double box[9], inv[9];
    const double* phi;
    const double3* field;
};

// MBX stores the three lattice vectors consecutively. The cutoff below half
// each face separation makes this fractional-image selection unique in range.
__device__ double3 image(double x, double y, double z, const FrameworkCell& cell) {
    const double* h=cell.box;
    const double* a=cell.inv;
    double u=a[0]*x+a[3]*y+a[6]*z;
    double v=a[1]*x+a[4]*y+a[7]*z;
    double w=a[2]*x+a[5]*y+a[8]*z;
    u-=floor(u+0.5); v-=floor(v+0.5); w-=floor(w+0.5);
    return make_double3(h[0]*u+h[3]*v+h[6]*w,h[1]*u+h[4]*v+h[7]*w,h[2]*u+h[5]*v+h[8]*w);
}

// One block per receiving site. Ordered tiles compact the dipole tensors on the
// GPU so all later SCF matvecs visit the same neighboring sites in the same order.
template<bool reuseTensors, bool useTable, bool reusePermanent, bool esp, class Geometry, class Candidates>
__global__ void real_permanent(int n, const double3* xyz, const double* q,
                  const double* factor, Geometry cell, double cutoff2, double alpha,
                  double acc, double gamma34, bool exact, double* phi, double3* field,
                  TensorPair* tensors, int* nrows, double2* memo, const unsigned char* same, const double2* dampingTable,
                  double2* permanent, unsigned* neighbors, const unsigned char* stationary, double4* realPart,
                  CleanRows rows, bool inducedOnly, Candidates cells) {
    int i=blockIdx.x, tid=threadIdx.x;
    const double3 ri=xyz[i];
    // Rows with no changed source in either sphere retain the previous
    // tensor list, neighbor mask, and per-site permanent contribution.
    constexpr bool framework = std::is_same_v<Geometry,FrameworkCell>;
    if constexpr (!framework) if(rows.size>=0) {
        bool changed=false;
        if(tid<rows.size) {
            const int j=rows.dirty[tid];
            changed = i==j || touches(ri,xyz[j],cell,cutoff2)
                     || touches(ri,rows.previous[j],cell,cutoff2);
        }
        if(!__syncthreads_or(changed)) {
            if(!tid) addReal(i,rows.values[i],phi,field,realPart);
            return;
        }
    }
    double sumphi=0, x=0,y=0,z=0;
    int used=0;
    __shared__ int count[threads/32];
    __shared__ double scratch[threads/32];
    for(int tile=0;tile<n;tile+=threads) {
        const int j=tile+tid;
        double3 r={0,0,0};
        double r2=0, radial=0, iso=0;
        // Exact adjacency bitsets. Only changed rows/columns require a cutoff
        // decision. Keep the original order in both the compacted tensor rows
        // and the FP64 reduction. Unchanged neighbors still use the NEW q[j].
        const int words=(n+31)/32;
        const size_t word=size_t(i)*words+j/32;
        const bool retained=neighbors && j<n && stationary[i] && stationary[j];
        const bool neighbor=retained && (neighbors[word] & (1u<<(j%32)));
        // Cached adjacency is already exact for stationary sites. Only
        // newly tested pairs need the broader spatial candidate filter.
        if(j<n && i!=j && (retained ? neighbor : cells.includes(i,j))) {
            const double3 rj=xyz[j];
            if constexpr (framework)
                r=image(ri.x-rj.x,ri.y-rj.y,ri.z-rj.z,cell);
            else
                r=make_double3(image(ri.x-rj.x,cell.x),image(ri.y-rj.y,cell.y),image(ri.z-rj.z,cell.z));
            r2=r.x*r.x+r.y*r.y+r.z*r.z;
            // A coincident intermolecular pair has no defined native electrostatic energy.
            // Propagate the singularity through the energy reduction.
            if (r2 == 0.0 && i/4 != j/4) sumphi = CUDART_NAN;
        }
        const bool hit = retained ? neighbor : (r2>0 && r2<cutoff2);
        if(hit) {
            // Even if this pair did not move, q[j] can change when another site in
            // its flexible molecule moved. Cache radial coefficients, never q or E.
            if (reusePermanent && same[i] && same[j]) {
                const size_t key=size_t(i)*n+j;
                const double2 v=permanent[key];
                const double e=q[j]*v.y;
                sumphi+=q[j]*v.x;
                x+=r.x*e; y+=r.y*e; z+=r.z*e;
                const double2 t=memo[key];
                radial=t.x;
                iso=t.y;
            } else {
                const double qj=q[j];
                const bool needCharge=!useTable || reusePermanent || qj!=0.0 || !(r2>1.e-60);
                const bool needTensor=exact && !(reuseTensors && same[i] && same[j]);
                if(exact && !needTensor) {
                    const double2 saved=memo[size_t(i)*n+j];
                    radial=saved.x;
                    iso=saved.y;
                }
                if(needCharge || needTensor) {
                    const double dist=sqrt(r2), ri1=rsqrt(r2), ri2=ri1*ri1;
                    const double arg=alpha*dist;
                    const auto split=esp ? water_esp::radial(dist,sqrt(cutoff2)) : water_esp::Radial{};
                    const double h=esp ? split.h : 2*invsqrtpi*alpha*exp(-arg*arg);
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
                    // Water charge exclusions and Thole parameters are unchanged.
                    const double dipoleDamping=intra && ((i%4)==0 || (j%4)==0) ? 0.626 : 0.055;
                    const bool espContact=esp && damped && r2 < 1.e-6*cutoff2;
                    const auto finite=espContact ?
                        water_esp::dampedContact(dist,sqrt(cutoff2),inv_a2,intra ? 0. : acc,dipoleDamping) :
                        water_esp::DampedContact{};
                    const double erfc_arg=esp ? 0. : erfc(arg);
                    const bool contact=!esp && damped && arg<1.0;
                    if(needCharge) {
                        const double v=esp ? (intra ? -water_esp::splitIntegralOverX(r2/cutoff2)/sqrt(cutoff2) :
                                                       split.potential) : (intra?-erf(arg):erfc_arg)*ri1;
                        const double damp=(intra||!damped)?0.0:exp(-acc*arg4);
                        // Two damped sites that are close: erfc(a) - exp(-u) is 1 - 1 there, over r and r^3 (and r^5 in the
                        // tensor below). With (1 - exp(-u)) / u and the Ewald part without its singularity nothing cancels:
                        // the forms of mbxRealPermanent in device/kernel_source.cpp. (Not further out: there the two parts
                        // are 1/r^3 each and their sum exp(-a^2).)
                        double base=v-damp*ri1;
                        double radial_field=(base+h)*ri2;
                        if(espContact) {
                            base=finite.potential;
                            radial_field=finite.field;
                        } else if(intra && !esp) {
                            // (-erf(a)/r + h) / r^2 without its difference
                            radial_field=-alpha3*full_electrostatics::ewald_first(arg);
                        } else if(contact) {
                            const double scale_charges=acc*inv_a2*inv_a2;
                            const double decay_charges=full_electrostatics::decay(acc*arg4);
                            base=scale_charges*r2*dist*decay_charges-erf(arg)*ri1;
                            radial_field=scale_charges*dist*decay_charges-alpha3*full_electrostatics::ewald_first(arg);
                        }
                        // acc^(1/4) * inv_a * Gamma(3/4, acc*arg4) < exp(-acc*arg4) / r = damp * ri1.
                        // Below 2^-56 * |base| (<= 1/8 ulp(base)), adding the tail rounds back to base.
                        const bool skipGamma=useTable && (damp*ri1 <= 0.0625*DBL_EPSILON*fabs(base));
                        const double s0=base+((intra||!damped||skipGamma)?0.0:pow(acc,0.25)*inv_a*gamma34*gamma_q34(acc*arg4,gamma34));
                        if constexpr (reusePermanent) permanent[size_t(i)*n+j]=make_double2(s0,radial_field);
                        const double e=qj*radial_field;
                        sumphi+=qj*s0;
                        x+=r.x*e; y+=r.y*e; z+=r.z*e;
                    }
                    if(needTensor) {
                        const size_t key = size_t(i)*n+j;
                        const double add=dipoleDamping;
                        const double u=add*arg4;
                        const double b1=((esp ? split.potential : erfc_arg*ri1)+h)*ri2;
                        const double b2=(3*b1+(esp ? split.b2extra : 2*alpha*alpha*h))*ri2;
                        iso=b1;
                        radial=b2;
                        if(espContact) {
                            iso=finite.isotropic;
                            radial=finite.radial;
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
                        if (reuseTensors) memo[key]=make_double2(radial,iso);
                    }
                }
            }
        }
        if(exact) {
            // Always retain full charge adjacency for the permanent term.
            const unsigned chargesMask=__ballot_sync(0xffffffffu,hit);
            const bool keep=hit && (!inducedOnly || (i%4!=3 && j%4!=3));
            const unsigned mask=__ballot_sync(0xffffffffu,keep);
            int lane=tid%32, w=tid/32;
            if(lane==0) {
                count[w]=__popc(mask);
                if(neighbors && j<n) neighbors[word]=chargesMask;
            }
            __syncthreads();
            int offset=used;
            for(int k=0;k<w;++k) offset+=count[k];
            if(keep) {
                offset+=__popc(mask & ((1u<<lane)-1u));
                tensors[size_t(i)*n+offset]={r,radial,iso,j};
            }
            for(int k=0;k<threads/32;++k) used+=count[k];
            __syncthreads();
        }
    }
    sumphi=block_sum(sumphi,scratch); x=block_sum(x,scratch); y=block_sum(y,scratch); z=block_sum(z,scratch);
    if(!tid) {
        const double value=sumphi-(esp ? water_esp::chargeSelf/sqrt(cutoff2) : 2*invsqrtpi*alpha)*q[i];
        double4 record=make_double4(x,y,z,value);
        if constexpr (framework) {
            // The static host drives polarization at all four MB-pol sites.
            // It is not a source in the mutual dipole matrix-vector products.
            const double3 host=cell.field[i];
            record=make_double4(x+host.x,y+host.y,z+host.z,value+cell.phi[i]);
        }
        if(rows.values) rows.values[i]=record;
        addReal(i,record,phi,field,realPart);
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
__global__ void scale(int dims,const double* pol,const double* v,double* physical,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims) physical[i]=sqrt(pol[i/3])*v[i];
}
template<bool realOnly, bool guardZeroPol=false>
__global__ void apply_field(int n, const TensorPair* pairs, const int* counts,
                            const double3* v, const double3* recip, double self,
                            const double* pol,const double3* original,double3* out,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    const int i=blockIdx.x, t=threadIdx.x;
    if constexpr (!realOnly && guardZeroPol) {
        if(pol[i]==0.0) {
            if(!t) out[i]=original[i];
            return;
        }
    }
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
template<bool guardZeroPol=false>
__global__ void combine_field(int n,const double3* real,const double3* recip,const double3* physical,
                              double self,const double* pol,const double3* original,double3* out,
                              const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double p=pol[i];
    const double3 orig=original[i];
    if constexpr (guardZeroPol) {
        if(p==0.0) { out[i]=orig; return; }
    }
    const double x=real[i].x,y=real[i].y,z=real[i].z,sq=sqrt(p);
    const double3 u=physical[i], rec=recip[i];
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
__global__ void dot_partial(int n,const double* a,const double* b,double* partial,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    __shared__ double scratch[threads/32];
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    double val=i<n?a[i]*b[i]:0.;
    val=block_sum(val,scratch);
    if(!threadIdx.x) partial[blockIdx.x]=val;
}
__global__ void finish_dot(int n,const double* partial,double* out,const int* stopped=nullptr) {
    if(stopped && *stopped) return;
    __shared__ double scratch[threads/32];
    double v=0;
    for(int i=threadIdx.x;i<n;i+=blockDim.x) v+=partial[i];
    v=block_sum(v,scratch);
    if(!threadIdx.x) *out=v;
}
void dot(Work& w,int n,const double* a,const double* b,double* out,cudaStream_t stream=nullptr,
         const int* stopped=nullptr) {
    int blocks=(n+threads-1)/threads;
    // The split, fused p^T A p matvec already wrote these partials.
    if(!(w.paths & WaterPCGFusion) || !mbx_gpu::inductionStreamOverlap || a!=w.p.p || b!=w.ap.p)
        dot_partial<<<blocks,threads,0,stream>>>(n,a,b,w.partial.p,stopped);
    finish_dot<<<1,threads,0,stream>>>(blocks,w.partial.p,out,stopped);
}
__global__ void finish_energy(Steps* s,double coulomb,bool framework) {
    s->ep*=0.5*coulomb;
    s->ei*=-0.5*coulomb;
    if(framework) s->ext*=0.5*coulomb;
    else s->ext=0.0;
}
#include "water_combined_dot.cuh"
void matvec(Work& w,int n,double self,const double* v,cudaStream_t mainStream=nullptr,const int* stopped=nullptr) {
    scale<<<(3*n+threads-1)/threads,threads,0,mainStream>>>(3*n,w.pol.p,v,w.physical.p,stopped);
    const bool split=mbx_gpu::inductionStreamOverlap;
    const bool guardPol=w.reciprocal.skippingMSite();
    auto& streams=w.inductionStreams;
    if(!mainStream) streams.prepare(n,split);
    streams.apply(split,
        [&]{w.reciprocal.apply(nullptr,w.physical.p,nullptr,w.rec_field.p,mainStream,stopped);},
        [&](cudaStream_t stream){
            apply_field<true><<<n,threads,0,stream>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                       nullptr,0.,nullptr,nullptr,streams.parts.p,stopped);
        },
        [&]{
            if((w.paths & WaterPCGFusion) && v==w.p.p) {
                if(guardPol)
                    combineAndDot<true><<<(3*n+threads-1)/threads,threads,0,mainStream>>>(3*n,
                        (const double*)streams.parts.p,w.rec_field.p,w.physical.p,self,w.pol.p,v,w.ap.p,w.partial.p,stopped);
                else
                    combineAndDot<false><<<(3*n+threads-1)/threads,threads,0,mainStream>>>(3*n,
                        (const double*)streams.parts.p,w.rec_field.p,w.physical.p,self,w.pol.p,v,w.ap.p,w.partial.p,stopped);
                return;
            }
            if(guardPol)
                combine_field<true><<<(n+threads-1)/threads,threads,0,mainStream>>>(n,streams.parts.p,(double3*)w.rec_field.p,
                           (double3*)w.physical.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,stopped);
            else
                combine_field<false><<<(n+threads-1)/threads,threads,0,mainStream>>>(n,streams.parts.p,(double3*)w.rec_field.p,
                           (double3*)w.physical.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,stopped);
        },
        [&]{
            if(guardPol)
                apply_field<false,true><<<n,threads,0,mainStream>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                         (double3*)w.rec_field.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,stopped);
            else
                apply_field<false,false><<<n,threads,0,mainStream>>>(n,w.pairs.p,w.neighbor_count.p,(double3*)w.physical.p,
                                         (double3*)w.rec_field.p,self,w.pol.p,(const double3*)v,(double3*)w.ap.p,stopped);
        },mainStream,(w.paths & WaterPMEFirst)!=0);
}
#include "water_predictor_step.cuh"
}  // namespace water_full

extern "C" int mbx_gpu_set_water_real_space_cell_list(int enabled) noexcept {
    const bool previous = water_full::cellListRequested;
    water_full::cellListRequested = enabled != 0;
    return previous;
}

extern "C" int mbx_gpu_water_set_native_cg(int enabled) noexcept {
    const bool saved = water_full::nativeCGInitialGuess;
    water_full::nativeCGInitialGuess = enabled != 0;
    return saved;
}

extern "C" bool mbx_full_water_reserve_pairs(int sites) {
    if (sites % 4 || !water_full::validPopulation(sites / 4)) return false;
    auto& w = full_electrostatics::workspace<water_full::Work>();
    if (size_t(sites) * sites > w.pairs.capacity) w.fields.ready = false;
    return w.pairs.tryReservePairs(sites);
}

static void solveWater(bool withFramework,int nmol,const double* xyz,const double* q,const double* pol,
    const double* polfac,const double* box,const double* inverse,const double* host_phi,const double* host_field,
    const int* mesh,const double* influence,int order,double cutoff,
    double alpha,double acc,double gamma34,double coulomb,double tolerance,int maxiter,int exact,
    double* eperm,double* eperm_ext,double* eind,int* iterations,double* residual) {
    using namespace water_full;
    if(!xyz || !q || !pol || !polfac || !box || !mesh || !influence || !eperm || !eind || !iterations || !residual)
        throw std::invalid_argument("missing water GPU data");
    if(!validPopulation(nmol) || !(alpha>0) || !(cutoff>0) || !(acc>0) || !(tolerance>0) || maxiter<=0)
        throw std::invalid_argument("unsupported water GPU parameters");
    auto* framework=withFramework && !host_phi && !host_field ? mbx_gpu_framework_field_active() : nullptr;
    FrameworkCell cell{};
    if(withFramework) {
        if(!inverse || !eperm_ext || (!framework && (!host_phi || !host_field)))
            throw std::invalid_argument("missing water framework potential or field");
        std::copy_n(box,9,cell.box);
        std::copy_n(inverse,9,cell.inv);
        for(int k=0;k<3;++k) {
            const double inverse_height=std::sqrt(inverse[k]*inverse[k]+inverse[k+3]*inverse[k+3]+inverse[k+6]*inverse[k+6]);
            if(!(inverse_height>0 && 2*cutoff*inverse_height<1))
                throw std::invalid_argument("water real-space cutoff reaches half a cell face separation");
        }
    } else {
        if(!(box[0]>2*cutoff && box[4]>2*cutoff && box[8]>2*cutoff))
            throw std::invalid_argument("unsupported bulk-water GPU parameters");
        for(int k:{1,2,3,5,6,7}) if(!(std::abs(box[k])<=1.e-10))
            throw std::invalid_argument("bulk-water GPU solver requires an orthorhombic cell");
    }
    // (a coordinate that is not a number has no mesh point: its index would be outside the mesh)
    double maxCoordinate=0.0;
    for(long k=0;k<3L*4*nmol;++k) {
        if(!std::isfinite(xyz[k])) throw std::invalid_argument("nonfinite water site coordinate");
        if(cellListRequested) maxCoordinate=std::max(maxCoordinate,std::abs(xyz[k]));
    }
    const int n=4*nmol, dims=3*n, blocks=(dims+threads-1)/threads;
    const double lengths[]={box[0],box[4],box[8]};
    Work& w = full_electrostatics::workspace<Work>();
    // A clean row skips writing both arrays, even after a failed larger solve.
    if (exact && (size_t(n)*n > w.pairs.capacity || size_t(n) > w.neighbor_count.capacity))
        w.fields.ready = false;
    w.reserve(n,exact!=0);
    const auto* req=exact && !withFramework ? activeRequest : nullptr;
    if(req && (!mbx_gpu::molecularPCG || req->count!=size_t(nmol)*9 || !req->next))
        throw std::invalid_argument("Invalid bulk-water PCG request");
    // Include the direct-only decomposition printed after the MC run.
    const bool esp=!withFramework && activeRequest && (accelerationModes & WaterESP);
    const unsigned paths=req ? accelerationModes : (esp ? WaterESP : 0u);
    const bool conditional=paths & WaterConditionalGraph;
    const bool overlap=paths & WaterPermanentOverlap;
    const bool neighborPCG=paths & WaterNeighborPCG;
    const bool predict=paths & (WaterMixedGuess|WaterESPGuess);
    const bool dx=paths & WaterCuFFTDx;
    if((esp && (predict || dx)) || ((paths & WaterMixedGuess) && (paths & WaterESPGuess)))
        throw std::invalid_argument("Select at most one water predictor and use PME for predictors and cuFFTDx");
    if(dx && (mesh[0]!=63 || mesh[1]!=63 || mesh[2]!=63))
        throw std::invalid_argument("Water cuFFTDx requires a 63 x 63 x 63 PME mesh");
    if((conditional || neighborPCG) && mbx_gpu::fp32DefectCorrection)
        throw std::invalid_argument("Conditional and neighbor PCG require the FP64 iteration loop");
    w.reciprocal.useDx=dx;
    // A negative cache key distinguishes the ESP operator even at equal mesh dimensions.
    const double splitKey=esp ? -1./cutoff : alpha;
    bool zeroMPol = (n % 4 == 0);
    if(zeroMPol && ((paths & WaterPolarizableSitesOnly) || (req && req->fastInterpolation)))
        for(int i=3;i<n;i+=4) if(pol[i]!=0.) { zeroMPol=false; break; }
    bool compact=paths & WaterPolarizableSitesOnly;
    if(!zeroMPol) compact=false;
    const unsigned selected=compact ? paths : paths & ~WaterPolarizableSitesOnly;
    if(w.paths!=selected) ++w.reciprocal.graphGeneration;
    const bool samePath=w.paths==selected;
    w.paths=selected;
    // The accepted-state key, including water in a framework. Only the exact molecular-PCG solve uses it.
    const MBXWarmStartKey* warmKey=exact && mbx_gpu::molecularPCG ? warm_start::active : nullptr;
    const bool warm=warmKey && warmKey->owner && warmKey->molecules==nmol;
    const bool checks=req && req->deviceChecks;
    const bool blocksCached=req && req->cacheBlocks;
    const bool keepXYZ=(paths & WaterResidentSites)!=0;
    const bool neighbors=req && (req->neighbors || keepXYZ);
    // A clean field row would skip populating a newly enabled neighbor bitset.
    const bool fieldMatch=w.fields.ready && samePath && (!neighbors || (w.siteCache.valid && w.siteCache.listValid));
    w.fields.ready=false;
    const bool geometryCached=blocksCached || neighbors;
    if(geometryCached)
        w.siteCache.prepare(n,xyz,pol,polfac,lengths,cutoff,splitKey,acc,gamma34,neighbors,blocksCached);
    else w.siteCache.valid=false;
    const bool skipMSite = req && req->fastInterpolation && zeroMPol && !mbx_gpu::fp32DefectCorrection;
    w.reciprocal.selectGather((req && req->fastInterpolation) || derivativeFastGather, skipMSite);
    // GeometryCache certifies equality in MBX site order, including virtual sites.
    // It invalidates all rows on changes in cell, cutoff, population or solver, and
    // remains invalid after an aborted solve. Never infer a match from the MC index.
    if(keepXYZ && w.xyz.capacity>=size_t(dims)) {
        int dirty=0;
        for(int i=0;i<n;++i)dirty+=!w.siteCache.flags[i];
        if(dirty<=16) {
            for(int i=0;i<n;) {
                if(w.siteCache.flags[i]){ ++i;continue; }
                int first=i++;
                while(i<n && !w.siteCache.flags[i])++i;
                check(cudaMemcpy(w.xyz.p+3*first,xyz+3*first,3*size_t(i-first)*sizeof(double),
                                 cudaMemcpyHostToDevice),"update moved water sites");
            }
            trialStats.partialUploads++;
            trialStats.siteCopies+=dirty;
        }else {
            w.xyz.upload(xyz,dims);
            trialStats.siteCopies+=n;
        }
    }else {
        w.xyz.upload(xyz,dims);
        if(keepXYZ)trialStats.siteCopies+=n;
    }
    w.parameters.update(w.charge,w.pol,w.factor,q,pol,polfac,n);
    if(esp) {
        w.espGrid.prepare(n,w.xyz.p,lengths,cutoff,w.reciprocal);
        mesh=w.espGrid.dims;
    } else w.reciprocal.prepare(n,w.xyz.p,lengths,mesh,order,alpha,influence,false,inverse);
    if(withFramework) {
        const double* field=nullptr;
        if(framework) {
            mbx_gpu_framework_field_sample(framework,n,w.xyz.p,box,mesh,order,alpha,cutoff,&cell.phi,&field);
        } else {
            w.host_phi.upload(host_phi,n);
            w.host_field.upload(host_field,dims);
            cell.phi=w.host_phi.p;
            field=w.host_field.p;
        }
        cell.field=reinterpret_cast<const double3*>(field);
    }
    auto reciprocalPermanent = [&] {
        w.reciprocal.apply(w.charge.p,nullptr,w.phi.p,w.field.p);
        if (saveChargePotential)
            check(cudaMemcpyAsync(saveChargePotential,w.phi.p,n*sizeof(double),cudaMemcpyDeviceToDevice),
                  "save reciprocal charge potential");
    };
    if(!overlap) reciprocalPermanent();
    bool reusePermanent = mbx_gpu::reuseWaterPermanent;
    const bool reuseTensors = !withFramework && exact && mbx_gpu::reuseWaterPairTensors &&
        w.tensorMemo.prepare(n,xyz,polfac,lengths,cutoff,splitKey,acc,gamma34,reusePermanent);
    const bool useTable = !withFramework && mbx_gpu_get_water_damping_table() &&
        prepareDampingTable(w.dampingTable, polfac, n, w.factor.p);
    CleanRows rows;
    const bool reuseField=(paths & WaterIncrementalField) && reuseTensors && reusePermanent;
    if(reuseField) rows=w.fields.begin(fieldMatch,n,w.tensorMemo.same,q);
    // Build on the input stream before the optional permanent-field fork.
    water_cells::View cells{};
    if(cellListRequested && !withFramework)
        cells=w.bulkCells.prepare(n,reinterpret_cast<const double3*>(w.xyz.p),lengths,cutoff,maxCoordinate);
    auto realPermanent = [&](cudaStream_t stream,double4* realPart) {
        auto kernel = [&](auto reuse, auto table, auto permanent, auto prolate, auto candidates) {
            real_permanent<decltype(reuse)::value,decltype(table)::value,decltype(permanent)::value,decltype(prolate)::value><<<n,threads,0,stream>>>(
                n,(double3*)w.xyz.p,w.charge.p,w.factor.p,make_double3(lengths[0],lengths[1],lengths[2]),
                cutoff*cutoff,alpha,acc,gamma34,exact!=0,w.phi.p,(double3*)w.field.p,w.pairs.p,
                w.neighbor_count.p,reuse ? w.tensorMemo.coefficients.p : nullptr,
                reuse ? w.tensorMemo.reuse.p : nullptr,table ? w.dampingTable.device.p : nullptr,
                permanent ? w.tensorMemo.permanent.p : nullptr,
                neighbors ? w.siteCache.adjacency.p : nullptr, neighbors ? w.siteCache.device.p : nullptr,realPart,rows,compact,candidates);
        };
        auto dispatch = [&](auto reuse, auto table, auto permanent) {
            auto dispatchCells = [&](auto prolate) {
                if(cells.bins) kernel(reuse,table,permanent,prolate,cells);
                else kernel(reuse,table,permanent,prolate,periodic_cells::Dense{});
            };
            if(esp) dispatchCells(std::true_type{});
            else dispatchCells(std::false_type{});
        };
        auto launch = [&](auto reuse, auto permanent) {
            if (useTable) dispatch(reuse, std::true_type{}, permanent);
            else dispatch(reuse, std::false_type{}, permanent);
        };
        if (reuseTensors && reusePermanent) launch(std::true_type{}, std::true_type{});
        else if (reuseTensors) launch(std::true_type{}, std::false_type{});
        else launch(std::false_type{}, std::false_type{});
    };
    if(withFramework) {
        // Bulk cache keys store only three box lengths. Use live lattice
        // vectors and fresh tensor rows when the cell can be triclinic.
        periodic_cells::View periodic{};
        if(cellListRequested)
            periodic=w.frameworkCells.prepare(n,reinterpret_cast<const double3*>(w.xyz.p),inverse,cutoff,maxCoordinate);
        auto launchFramework = [&](auto candidates) {
            real_permanent<false,false,false,false><<<n,threads>>>(
                n,(double3*)w.xyz.p,w.charge.p,w.factor.p,cell,cutoff*cutoff,alpha,acc,gamma34,exact!=0,
                w.phi.p,(double3*)w.field.p,w.pairs.p,w.neighbor_count.p,
                nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,rows,false,candidates);
        };
        if(periodic.siteBins) launchFramework(periodic);
        else launchFramework(periodic_cells::Dense{});
    } else if(overlap) {
        w.permanentStreams.apply(n,realPermanent,reciprocalPermanent,w.phi.p,
                                 reinterpret_cast<double3*>(w.field.p));
    } else realPermanent(nullptr,nullptr);
    if(reuseField)
        check(cudaMemcpyAsync(w.fields.previous.p,w.xyz.p,sizeof(double)*dims,cudaMemcpyDeviceToDevice),
              "record previous real field sources");
    initial_mu<<<blocks,threads>>>(dims,w.pol.p,w.field.p,exact!=0,
                                   (nativeCGInitialGuess || withFramework || !mbx_gpu::molecularPCG) &&
                                   !mbx_gpu::inductionGeometryGuess,w.mu.p);
    Steps* s=w.steps.p;
    *iterations=0; *residual=0;
    if(exact) {
        const double self=esp ? water_esp::dipoleSelf/(cutoff*cutoff*cutoff) :
                                (4.0/3.0)*alpha*alpha*alpha*invsqrtpi;
        const bool geometryGuess = mbx_gpu::inductionGeometryGuess;
        bool factorReady = geometryGuess || blocksCached;
        if (geometryGuess) {
            if (!mbx_gpu::molecularPCG) throw std::invalid_argument("The molecular dipole guess requires molecular PCG");
            molecular_pcg::molecularGuess<4>(w,n,blocksCached ? w.siteCache.device.p+n : nullptr);
        } else if(blocksCached) {
            molecular_pcg::factorMolecules<4>(w,n,w.siteCache.device.p+n);
        }
        if(warm) {
            w.warm.begin(*warmKey,nmol,warm_start::cellKey(box,cutoff,splitKey,acc,gamma34),mesh,w.mu.p);
            if(w.warm.hit) ++trialStats.warm; else ++trialStats.cold;
            if(w.warm.hit && warmKey->added>=0 && warmKey->added<nmol) {
                if(!factorReady) molecular_pcg::factorMolecules<4>(w,n);
                factorReady=true;
                w.warm.predictMolecule(warmKey->added,nmol,w.pairs.p,w.neighbor_count.p,w.pol.p,w.field.p,
                                       w.pcg.inverse.p,w.mu.p);
            }
        }
        matvec(w,n,self,w.mu.p);
        init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p);
        // A mixed or ESP predictor refines the (warm-started) iterate and keeps it if the residual grows.
        if(predict) {
            if(!factorReady) molecular_pcg::factorMolecules<4>(w,n);
            factorReady=true;
            predictCorrection(w,n,lengths,alpha,cutoff,self,tolerance,(paths & WaterESPGuess)!=0);
        }
        if (mbx_gpu::molecularPCG) {
            molecular_pcg::solve<4>(w,n,tolerance,self,maxiter,
                [&](const double* v,cudaStream_t stream=nullptr,const int* stopped=nullptr) { matvec(w,n,self,v,stream,stopped); },
                [&](const double* a,const double* b,double* result,cudaStream_t stream=nullptr,const int* stopped=nullptr) {
                    dot(w,dims,a,b,result,stream,stopped);
                },
                [&] { init_residual<<<blocks,threads>>>(dims,w.pol.p,w.field.p,w.ap.p,w.residual.p,w.p.p); },
                mbx_gpu::batchInductionChecks,iterations,residual,factorReady,checks,
                (paths & WaterPCGFusion)!=0,(paths & WaterPMEFirst)!=0,
                conditional ? &w.conditional : nullptr,neighborPCG ? &w.neighborPCG : nullptr);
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
        if(warm) w.warm.save(dims,w.mu.p);
        scale<<<blocks,threads>>>(dims,w.pol.p,w.mu.p,w.physical.p);
    }
    dot(w,n,w.charge.p,w.phi.p,&s->ep);
    dot(w,dims,exact?w.physical.p:w.mu.p,w.field.p,&s->ei);
    // For x=mu/sqrt(alpha), b=sqrt(alpha)*E and the true residual r=b-Ax,
    // F(x)=x^T A x/2-x^T b = -x^T b/2 - x^T r/2. The PCG exit
    // has already applied the full periodic operator to this iterate.
    const bool trialPCG=exact && mbx_gpu::molecularPCG &&
                        (mbx_gpu::fp32DefectCorrection || mbx_gpu::hylleraasEnergy);
    const bool variational=trialPCG && mbx_gpu::hylleraasEnergy;
    if(variational) dot(w,dims,w.mu.p,w.residual.p,&s->xr);
    // MBX counts the first half of q * phi_host in ep. Report the other
    // half separately, independent of the induced dipole energy.
    if(withFramework) dot(w,n,w.charge.p,cell.phi,&s->ext);
    finish_energy<<<1,1>>>(s,coulomb,withFramework);
    // (a kernel above that did not start leaves the energies of an earlier call in its buffers)
    check(cudaGetLastError(),"launch water electrostatic kernels");
    static_assert(offsetof(Steps,ext)==offsetof(Steps,ep)+2*sizeof(double));
    static_assert(offsetof(Steps,xr)==offsetof(Steps,ep)+3*sizeof(double));
    double result[4];
    check(cudaMemcpy(result,&s->ep,(variational ? 4 : withFramework ? 3 : 2)*sizeof(double),cudaMemcpyDeviceToHost),"water electrostatic energies");
    *eperm=result[0]; *eind=result[1];
    if(withFramework) *eperm_ext=result[2];
    if(trialPCG) {
        const double correction=variational ? -0.5*coulomb*result[3] : 0.0;
        *eind+=correction;
        const auto& dc=molecular_pcg::lastDefect;
        mbx_gpu::lastTrialPCG={dc.innerSteps,dc.corrections,dc.fallbacks,*residual,correction,true};
    }
    if(!std::isfinite(*eperm) || !std::isfinite(*eind) || (withFramework && !std::isfinite(*eperm_ext)))
        throw std::runtime_error("nonfinite MBX CUDA water energy");
    if(esp) {
        if(exact) ++pathStats.fullESP; else ++pathStats.fullESPDirect;
        if(activeRequest->espMeshCell) ++pathStats.espStencil;
        for(int i=0;i<3;++i) pathStats.lastMesh[i]=mesh[i];
    }
    if (warm) w.warm.commit();
    if(req) {
        pathStats.conditional+=conditional;
        pathStats.overlap+=overlap;
        pathStats.neighbor+=neighborPCG;
        pathStats.dx+=dx;
        pathStats.pmeFirst+=bool(paths & WaterPMEFirst);
        pathStats.active+=compact;
        pathStats.fusion+=bool(paths & WaterPCGFusion);
        pathStats.retained+=rows.size>=0;
        pathStats.fresh+=reuseField && rows.size<0;
        w.fields.ready=reuseField;
    }
    if (checks) ++trialStats.checks;
    if (req && req->fastInterpolation) ++trialStats.gathers;
    w.siteCache.valid=geometryCached;
    if (reuseTensors) {
        w.tensorMemo.permanentValid=reusePermanent;
        w.tensorMemo.valid=true;
    }
    if (exact) {
        ++mbx_gpu::completedFullSCFSolves;
        mbx_gpu::completedFullSCFIterations += static_cast<unsigned long long>(*iterations);
        if (mbx_gpu::molecularPCG) ++mbx_gpu::completedMolecularPCGCalls;
    }
    if (exact && mbx_gpu::inductionGeometryGuess) ++molecular_pcg::statistics.geometryGuessCalls;
    mbx_gpu::add_completed_call();
}

extern "C" void mbx_full_water(int nmol,const double* xyz,const double* q,const double* pol,
    const double* polfac,const double* box,const int* mesh,const double* influence,int order,double cutoff,
    double alpha,double acc,double gamma34,double coulomb,double tolerance,int maxiter,int exact,
    double* eperm,double* eind,int* iterations,double* residual) {
    solveWater(false,nmol,xyz,q,pol,polfac,box,nullptr,nullptr,nullptr,mesh,influence,order,cutoff,
               alpha,acc,gamma34,coulomb,tolerance,maxiter,exact,eperm,nullptr,eind,iterations,residual);
}

extern "C" void mbx_full_water_framework(int nmol,const double* xyz,const double* q,const double* pol,
    const double* polfac,const double* box,const double* inverse,const double* host_phi,const double* host_field,
    const int* mesh,const double* influence,int order,double cutoff,
    double alpha,double acc,double gamma34,double coulomb,double tolerance,int maxiter,int exact,
    double* eperm,double* eperm_ext,double* eind,int* iterations,double* residual) {
    solveWater(true,nmol,xyz,q,pol,polfac,box,inverse,host_phi,host_field,mesh,influence,order,cutoff,
               alpha,acc,gamma34,coulomb,tolerance,maxiter,exact,eperm,eperm_ext,eind,iterations,residual);
}

extern "C" unsigned long long mbx_gpu_pme_induction_geometry_guess_calls() noexcept {
    return molecular_pcg::statistics.geometryGuessCalls;
}

extern "C" void mbx_gpu_solver_diagnostic_counters(unsigned long long* values) noexcept {
    if(!values) return;
    values[0]=molecular_pcg::statistics.calls;
    values[1]=molecular_pcg::statistics.iterations;
    values[2]=molecular_pcg::statistics.residualReplacements;
    values[3]=warm_start::statistics.warm;
    values[4]=warm_start::statistics.cold;
    values[5]=warm_start::statistics.predicted;
    values[6]=pcg_graph::statistics.captures;
    values[7]=pcg_graph::statistics.serialReplays + pcg_graph::statistics.overlapReplays;
    values[8]=pcg_graph::statistics.fallbacks;
    values[9]=pcg_graph::statistics.polls;
    values[10]=molecular_pcg::conditionalStatistics.captures;
    values[11]=molecular_pcg::conditionalStatistics.launches;
    values[12]=molecular_pcg::conditionalStatistics.activeSteps;
    values[13]=molecular_pcg::conditionalStatistics.readbacks;
    values[14]=std::max(molecular_pcg::statistics.deviceChecks, water_full::trialStats.checks);
    values[15]=water_full::trialStats.partialUploads;
    values[16]=water_full::trialStats.siteCopies;
    values[17]=water_full::pathStats.overlap;
}

#include "water_derivatives.cuh"
