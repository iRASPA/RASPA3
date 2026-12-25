// Periodic OHHM gradients at stationary induced dipoles. The permanent
// potential is also needed for the geometry derivative of the charges.
extern "C" int mbx_gpu_set_water_damping_table(int value) noexcept;
extern "C" int mbx_gpu_set_influence_layout(int value) noexcept;

namespace water_full {
__global__ void realDerivatives(int n, const TensorPair* pairs, const int* counts,
                                const double* charge, const double* factor, const double3* mu,
                                const double* permanent, const double* reciprocalCharge,
                                double alpha, double* phi, double* gradient, double* virial) {
    const int i = blockIdx.x;
    const double qi = charge[i];
    const double mi[] = {mu[i].x, mu[i].y, mu[i].z};
    double g[3]{}, potential = 0, v[6]{};
    for (int k = threadIdx.x; k < counts[i]; k += threads) {
        const auto pair = pairs[size_t(i) * n + k];
        const int j = pair.source;
        const double r[] = {pair.r.x, pair.r.y, pair.r.z};
        const double mj[] = {mu[j].x, mu[j].y, mu[j].z};
        const double r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
        const double d = sqrt(r2), inv = 1 / d, inv2 = 1 / r2;
        const bool intra = i / 4 == j / 4;
        const double product = factor[i]*factor[j];
        const bool damp = product > DBL_EPSILON;
        const double x = damp ? r2*r2*pow(product, -2.0 / 3.0) : 0.0;
        const double uc = 0.4*x, ud = (intra && (i%4 == 0 || j%4 == 0) ? 0.626 : 0.055)*x;
        double s1, s2, s3;
        if (alpha*d < 1.0 && (intra || damp)) {
            const double a = alpha*d, a3 = alpha*alpha*alpha, a5 = a3*alpha*alpha;
            s1 = -a3*full_electrostatics::ewald_first(a);
            s2 = -a5*full_electrostatics::ewald_second(a);
            if (!intra) {
                const double dc = full_electrostatics::decay(uc);
                s1 += uc*dc*inv*inv2;
                s2 += uc*(3*dc - 4*exp(-uc))*inv*inv2*inv2;
            }
            const double dipole = damp ? ud*(15*full_electrostatics::decay(ud) - 16*(1+ud)*exp(-ud)) : 15.0;
            s3 = dipole*inv*inv2*inv2*inv2 - a5*alpha*alpha*full_electrostatics::ewald_third(a);
        } else {
            const double h = 2*invsqrtpi*alpha*exp(-alpha*alpha*r2);
            const double b1 = (erfc(alpha*d)*inv + h)*inv2;
            const double b2 = (3*b1 + 2*alpha*alpha*h)*inv2;
            const double b3 = (5*b2 + 4*alpha*alpha*alpha*alpha*h)*inv2;
            const double dc = intra ? 1.0 : (damp ? exp(-uc) : 0.0);
            s1 = b1 - dc*inv*inv2;
            s2 = b2 - (intra ? 3.0 : (3 + 4*uc)*dc)*inv*inv2*inv2;
            s3 = b3 - (damp ? (15+16*ud+16*ud*ud)*exp(-ud)*inv*inv2*inv2*inv2 : 0.0);
        }
        double ti = 0, tj = 0, dotMu = 0;
        for (int a = 0; a < 3; ++a) {
            ti += r[a]*mi[a];
            tj += r[a]*mj[a];
            dotMu += mi[a]*mj[a];
        }
        potential += tj*s1;
        const double qj = charge[j];
        const double radial = -qi*qj*s1 - (qi*tj-qj*ti)*s2 + ti*tj*s3 - dotMu*pair.radial;
        double force[3];
        for (int a = 0; a < 3; ++a) {
            force[a] = radial*r[a] + (qi*mj[a]-qj*mi[a])*s1 - (ti*mj[a]+tj*mi[a])*pair.radial;
            g[a] += force[a];
        }
        // Ordered pairs are visited twice. Use the symmetric strain derivative.
        int p = 0;
        for (int a = 0; a < 3; ++a)
            for (int b = a; b < 3; ++b) v[p++] -= 0.25*(r[a]*force[b] + r[b]*force[a]);
    }
    __shared__ double tmp[threads/32];
    potential = block_sum(potential, tmp);
    for (int a = 0; a < 3; ++a) g[a] = block_sum(g[a], tmp);
    for (int a = 0; a < 6; ++a) v[a] = block_sum(v[a], tmp);
    if (!threadIdx.x) {
        phi[i] += permanent[i] - reciprocalCharge[i] + potential;
        int p = 0;
        for (int a = 0; a < 3; ++a) {
            gradient[3*i+a] += g[a];
            for (int b = a; b < 3; ++b) {
                atomicAdd(virial+3*a+b,v[p]);
                if (a != b) atomicAdd(virial+3*b+a,v[p]);
                ++p;
            }
        }
    }
}
struct DerivativeBuffers {
    Buffer<double> phi, grad, virial, chargeOnly;
};
struct DerivativeScope {
    const WaterSolveRequest* request = activeRequest;
    unsigned modes = accelerationModes;
    const MBXWarmStartKey* warm = warm_start::active;
    bool defect = mbx_gpu::fp32DefectCorrection;
    bool hylleraas = mbx_gpu::hylleraasEnergy;
    decltype(saveChargePotential) savedPotential = saveChargePotential;
    bool pcg = mbx_gpu::molecularPCG;
    bool guess = mbx_gpu::inductionGeometryGuess;
    bool native = nativeCGInitialGuess;
    bool overlap = mbx_gpu::inductionStreamOverlap;
    int graph = pcg_graph::graphOverride;
    int damping = mbx_gpu_set_water_damping_table(1);
    int layout = mbx_gpu_set_influence_layout(1);
#ifdef MBX_HAS_WATER_DERIVATIVE_FAST_GATHER
    bool fastGather = derivativeFastGather;
#endif
    DerivativeScope() {
        activeRequest = nullptr;
        accelerationModes = 0;
        warm_start::active = nullptr;
        mbx_gpu::fp32DefectCorrection = false;
        mbx_gpu::hylleraasEnergy = false;
#ifdef MBX_HAS_WATER_DERIVATIVE_FAST_GATHER
        mbx_set_water_derivative_fast_gather(1);
#endif
    }
    ~DerivativeScope() {
        mbx_gpu::molecularPCG = pcg;
        mbx_gpu::inductionGeometryGuess = guess;
        nativeCGInitialGuess = native;
        mbx_gpu::inductionStreamOverlap = overlap;
        pcg_graph::graphOverride = graph;
        mbx_gpu_set_water_damping_table(damping);
        mbx_gpu_set_influence_layout(layout);
#ifdef MBX_HAS_WATER_DERIVATIVE_FAST_GATHER
        mbx_set_water_derivative_fast_gather(fastGather ? 1 : 0);
#endif
        saveChargePotential = savedPotential;
        activeRequest = request;
        accelerationModes = modes;
        warm_start::active = warm;
        mbx_gpu::fp32DefectCorrection = defect;
        mbx_gpu::hylleraasEnergy = hylleraas;
    }
};
}  // namespace water_full

extern "C" int raspa_gpu_water_electrostatic_derivatives(
    int nmol, const double* xyz, const double* q, const double* pol, const double* factor,
    const double* box, const int* mesh, const double* influence, double cutoff, double alpha, double coulomb,
    double tolerance, int maxiter, int pcg, double* phi, double* gradient, double* virial, double* stats) {
    using namespace water_full;
    try {
        if (!validPopulation(nmol) || !phi || !gradient || !virial || !stats) return 1;
        const int n = nmol*4;
        if (!mbx_full_water_reserve_pairs(n)) return 2;
        auto& d = full_electrostatics::workspace<DerivativeBuffers>();
        d.phi.reserve(n);
        d.grad.reserve(3*n);
        d.virial.reserve(9);
        d.chargeOnly.reserve(n);
        DerivativeScope restore;
        saveChargePotential = d.chargeOnly.p;
        mbx_gpu::molecularPCG = pcg != 0;
        mbx_gpu::inductionGeometryGuess = false;
        nativeCGInitialGuess = true;
        mbx_gpu::inductionStreamOverlap = true;
        if (pcg != 0) pcg_graph::graphOverride = 1;
        int iterations{};
        mbx_full_water(nmol,xyz,q,pol,factor,box,mesh,influence,6,cutoff,alpha,0.4,1.2254167024651776,
                       coulomb,tolerance,maxiter,1,stats,stats+1,&iterations,stats+3);
        stats[2] = iterations;
        Work& w = full_electrostatics::workspace<Work>();
        check(cudaMemset(d.virial.p,0,9*sizeof(double)), "zero electrostatic virial");
        w.reciprocal.derivatives(w.charge.p,w.physical.p,d.phi.p,d.grad.p,d.virial.p,alpha);
        realDerivatives<<<n,threads>>>(n,w.pairs.p,w.neighbor_count.p,w.charge.p,w.factor.p,
                                     reinterpret_cast<const double3*>(w.physical.p),w.phi.p,d.chargeOnly.p,
                                     alpha,d.phi.p,d.grad.p,d.virial.p);
        check(cudaGetLastError(),"real-space electrostatic derivatives");
        check(cudaMemcpy(phi,d.phi.p,n*sizeof(double),cudaMemcpyDeviceToHost),"water potential");
        check(cudaMemcpy(gradient,d.grad.p,3*n*sizeof(double),cudaMemcpyDeviceToHost),"water gradients");
        check(cudaMemcpy(virial,d.virial.p,9*sizeof(double),cudaMemcpyDeviceToHost),"water virial");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"MBX water electrostatics: %s\n",e.what());
        return 3;
    }
}
