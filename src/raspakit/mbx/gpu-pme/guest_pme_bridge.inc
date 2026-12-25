// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme. prepare.py includes this file in the class body of helPME's
// PMEInstance in a working copy of MBX 1.4.0 (commit 0e01b75). helPME is distributed under the BSD 3-Clause
// license. tryCudaPotential sends single-rank, conventional Coulomb PME calls of computePRecHelper to the CUDA
// companion library (guest_pme_cuda.h). All other calls keep the CPU path of helPME. The last step of
// tryCudaPotential follows the accumulation at the end of computePRecHelper. warnIfDistortedMesh reports a PME
// mesh with a bad shape on the CPU path and on the device path.

    // prepare.py calls this function at the end of setLatticeVectors. The cell and the FFT dimensions are then known.
    void warnIfDistortedMesh() {
        if (algorithmType_ != AlgorithmType::PME || (rPower_ != 1 && rPower_ != 6) ||
            myNodeRankA_ || myNodeRankB_ || myNodeRankC_ ||
            gridDimensionA_ <= 0 || gridDimensionB_ <= 0 || gridDimensionC_ <= 0 ||
            !(cellA_ > 0 && cellB_ > 0 && cellC_ > 0)) return;

        const double da = double(cellA_) / gridDimensionA_;
        const double db = double(cellB_) / gridDimensionB_;
        const double dc = double(cellC_) / gridDimensionC_;
        const double ratio = std::max({da, db, dc}) / std::min({da, db, dc});
        const double shape = std::abs(double(cellVolume()) / cellA_ / cellB_ / cellC_);
        if (!(shape > 0) || !std::isfinite(shape) || !std::isfinite(ratio)) return;
        const unsigned flags = (shape < 0.5 ? 1U : 0U) | (ratio > 2.0 ? 2U : 0U);
        if (!flags) return;

        // A trial constructs new PME instances. Remember each reason across instances.
        static std::atomic<unsigned> reported[2]{};
        auto &seen = reported[rPower_ == 6];
        if ((seen.load(std::memory_order_relaxed) & flags) == flags ||
            (seen.fetch_or(flags, std::memory_order_relaxed) & flags) == flags) return;
        std::ostringstream message;
        message << "[MBX PME] Warning: distorted " << (rPower_ == 1 ? "electrostatic" : "dispersion")
                << " mesh " << gridDimensionA_ << 'x' << gridDimensionB_ << 'x' << gridDimensionC_
                << ", axis spacings (cell length units) = " << da << ", " << db << ", " << dc
                << ", |V|/(abc)=" << shape << ", max/min axis spacing=" << ratio
                << ". Check energy convergence against a finer mesh.\n";
        std::cerr << message.str();
    }

    // Starting grid points and spline rows of every site, in the layout of mbx_gpu::Sites.
    struct CudaSplineTable {
        std::vector<int> starts;     // [site][axis]
        std::vector<double> values;  // [site][axis][derivative][spline index]
        int count = 0;
        int degree = -1;
        unsigned long long id = 0;   // value from mbx_gpu::new_table_id(), 0 if the table is not kept
    };

    CudaSplineTable makeCudaSplines(const RealMat &points, int degree) const {
        const int count = static_cast<int>(points.nRows());
        const size_t axisSize = size_t(degree + 1) * splineOrder_;
        const int dimensions[] = {gridDimensionA_, gridDimensionB_, gridDimensionC_};
        CudaSplineTable table;
        table.count = count;
        table.degree = degree;
        table.starts.resize(size_t(count) * 3);
        table.values.resize(size_t(count) * 3 * axisSize);
        // A thread team costs more than it saves for few sites. Each site gets the same values on any thread.
#pragma omp parallel for num_threads(nThreads_) if (count >= 2048)
        for (int i = 0; i < count; ++i) {
            const auto splines = makeBSplines(points[i], degree);
            const Spline *axes[] = {&std::get<0>(splines), &std::get<1>(splines), &std::get<2>(splines)};
            for (int axis = 0; axis < 3; ++axis) {
                const size_t offset = size_t(i) * 3 + axis;
                // In makeBSplines, aCoord - floor(aCoord) can round up to exactly 1. The start is then equal to
                // the grid dimension, and the spline (distance 0) starts at grid point 0 of the same image.
                const int start = axes[axis]->startingGridPoint();
                table.starts[offset] = start >= dimensions[axis] ? start - dimensions[axis] : start;
                std::copy_n((*axes[axis])[0], axisSize, table.values.data() + offset * axisSize);
            }
        }
        return table;
    }

    // All reciprocal calls of one MBX evaluation use the same sites: the permanent field, each dipole
    // iteration and the gradient steps. The dipole sites are the leading rows when external charges follow
    // them. Keep the last source table of this instance. Use it again while the coordinates (bit for bit), the
    // reciprocal vectors, the mesh and the spline order are the same and its degree is sufficient. Row d of a
    // helPME B-spline does not depend on the highest derivative of the spline, so a table of a higher degree
    // gives the same values for a lower degree.
    struct CudaSplineCache {
        std::vector<Real> coordinates;  // [site][xyz] (Angstrom), copy of the points of the table
        std::array<Real, 9> recVecs{};
        std::array<int, 4> mesh{{0, 0, 0, 0}};
        CudaSplineTable table;
    } cudaSplineCache_;

    // Returns a table whose first points.nRows() sites hold at least `degree` derivatives for these points.
    const CudaSplineTable &cudaSourceSplines(const RealMat &points, int degree) {
        CudaSplineCache &cache = cudaSplineCache_;
        const std::array<int, 4> mesh{{gridDimensionA_, gridDimensionB_, gridDimensionC_, splineOrder_}};
        const size_t n = points.nRows() * 3;
        const bool kept = points.nCols() == 3;
        if (kept && cache.table.degree >= degree && cache.mesh == mesh && cache.coordinates.size() >= n &&
            std::memcmp(cache.recVecs.data(), recVecs_[0], sizeof(cache.recVecs)) == 0 &&
            std::memcmp(cache.coordinates.data(), points[0], n * sizeof(Real)) == 0)
            return cache.table;
        cache.coordinates.clear();  // no match while the table is rebuilt, also if the rebuild throws
        cache.table = makeCudaSplines(points, degree);
        if (kept) {
            cache.table.id = mbx_gpu::new_table_id();
            cache.coordinates.assign(points[0], points[0] + n);
            std::memcpy(cache.recVecs.data(), recVecs_[0], sizeof(cache.recVecs));
            cache.mesh = mesh;
        }
        return cache.table;
    }

    std::vector<int> cudaDerivativeOrders(int degree, bool onlyShell) const {
        const int first = onlyShell ? nCartesian(degree - 1) : 0;
        std::vector<int> orders;
        orders.reserve(3 * (nCartesian(degree) - first));
        for (int i = first; i < nCartesian(degree); ++i)
            orders.insert(orders.end(), angMomIterator_[i].begin(), angMomIterator_[i].end());
        return orders;
    }

    // Every input of cacheInfluenceFunctionImpl for single-rank conventional PME: the mesh and the spline order
    // (they give myNumKSumTerms, mVals and splineMod), kappa, the scale factor, the volume, the reciprocal
    // vectors and rPower (it selects the kernel). firstKSumTerm is 0 for one node, and nThreads_ does not
    // change the values.
    mbx_gpu::InfluenceKey cudaInfluenceKey() {
        mbx_gpu::InfluenceKey key{};
        std::copy_n(recVecs_[0], 9, key.reciprocal);
        key.volume = cellVolume();
        key.kappa = kappa_;
        key.scale = scaleFactor_;
        key.a = gridDimensionA_;
        key.b = gridDimensionB_;
        key.c = gridDimensionC_;
        key.order = splineOrder_;
        key.power = rPower_;
        return key;
    }

    // MBX makes a new PMEInstance for every evaluation and calls setup() and setLatticeVectors() one time. The
    // "has changed" flags of helPME then stay set, and updateInfluenceFunction() builds the influence function
    // again on every CPU call. The device path keeps its own copies per host thread instead. Equal key bytes give
    // equal values. The least recently used entry is replaced. A device call does not update
    // cachedInfluenceFunction_ (see cudaCpuInfluenceStale_).
    const RealVec &cudaInfluenceFunction(const mbx_gpu::InfluenceKey &key) {
        struct Entry {
            mbx_gpu::InfluenceKey key{};
            bool valid = false;
            RealVec values;
        };
        static thread_local Entry entries[2];
        static thread_local int victim = 0;
        for (int slot = 0; slot < 2; ++slot) {
            if (entries[slot].valid && mbx_gpu::same_key(entries[slot].key, key)) {
                victim = 1 - slot;
                return entries[slot].values;
            }
        }
        const int slot = victim;
        Entry &entry = entries[slot];
        entry.valid = false;  // stays invalid if the build throws
        cacheInfluenceFunctionFxn_(myNumKSumTermsA_, myNumKSumTermsB_, myNumKSumTermsC_, firstKSumTermA_,
                                   firstKSumTermB_, firstKSumTermC_, scaleFactor_, entry.values, recVecs_,
                                   cellVolume(), kappa_, &splineModA_[0], &splineModB_[0], &splineModC_[0],
                                   mValsA_.data(), mValsB_.data(), mValsC_.data(), nThreads_);
        entry.key = key;
        entry.valid = true;
        victim = 1 - slot;
        return entry.values;
    }

    // True when this thread asked for the device and a loaded library defines the companion functions.
    static bool cudaRequested() {
        return std::is_same<Real, double>::value && &mbx_gpu_pme_is_enabled != nullptr && mbx_gpu_pme_is_enabled();
    }

    // The bridge in the patched MBX and the companion must come from the same src/raspakit/mbx/gpu-pme.
    static void cudaCheckCompanion() {
        const int version = &mbx_gpu_pme_library_version != nullptr ? mbx_gpu_pme_library_version() : 0;
        if (version == MBX_GPU_PME_ABI_VERSION && &mbx_gpu::potential != nullptr && &mbx_gpu::new_table_id != nullptr)
            return;
        throw std::runtime_error("MBX CUDA PME: the patched MBX uses interface version " +
                                 std::to_string(MBX_GPU_PME_ABI_VERSION) + ", but the loaded libmbx_guest_pme_cuda " +
                                 (version ? "has version " + std::to_string(version) : std::string("is older")) +
                                 ". Install MBX and the companion again with src/raspakit/mbx/gpu-pme/install.sh of this "
                                 "RASPA and rebuild RASPA.");
    }

    // CPU back end that setupCalculationMetadata did not build because this thread asked for the device.
    // The device path does not use the FFTW plans or the two FFT workspaces. Every CPU entry point
    // (computePRecHelper through tryCudaPotential, spreadParameters, forwardTransform and inverseTransform)
    // builds them first.
    bool cudaCpuBackendDeferred_ = false;
    size_t cudaDeferredScratch_ = 0;  // complex values in each FFT workspace

    // An FFTW wrapper without plans. Its destroy() calls fftw_destroy_plan(NULL), which does nothing.
    struct CudaNoFFT : FFTWWrapper<Real> {
        CudaNoFFT() {
            using Plan = typename FFTWTypes<Real>::Plan;
            this->forwardPlan_ = this->inversePlan_ = Plan();
            this->forwardInPlacePlan_ = this->inverseInPlacePlan_ = Plan();
            this->realToComplexPlan_ = this->complexToRealPlan_ = Plan();
            this->fftDimension_ = 0;
            this->transformFlags_ = 0;
        }
    };

    // Called by setupCalculationMetadata (prepare.py) for conventional PME, after the mesh is known and
    // before it builds the FFTW plans. Returns true if it deferred the CPU back end.
    bool cudaDeferCpuBackend() {
        cudaCpuBackendDeferred_ = cudaRequested() && rPower_ == 1 && algorithmType_ == AlgorithmType::PME &&
                                  numNodesA_ == 1 && numNodesB_ == 1 && numNodesC_ == 1 &&
                                  gridDimensionA_ >= splineOrder_ && gridDimensionB_ >= splineOrder_ &&
                                  gridDimensionC_ >= splineOrder_;
        cudaDeferredScratch_ = 0;
        if (!cudaCpuBackendDeferred_) return false;
        fftHelperA_ = CudaNoFFT();
        fftHelperB_ = CudaNoFFT();
        fftHelperC_ = CudaNoFFT();
        compressionCoefficientsA_ = RealMat();
        compressionCoefficientsB_ = RealMat();
        compressionCoefficientsC_ = RealMat();
        // The workspace size of helPME's conventional PME branch.
        cudaDeferredScratch_ = (size_t)myGridDimensionC_ * myComplexGridDimensionA_ * myGridDimensionB_;
        return true;
    }

    // True after the first device call on this instance. Then cachedInfluenceFunction_ can be old or empty.
    bool cudaCpuInfluenceStale_ = false;

    // Builds the CPU back end exactly as setupCalculationMetadata would have built it. A later setup for
    // compressed PME builds its own back end, and then only the flag is cleared.
    void cudaRestoreCpuBackend() {
        // setup() and setLatticeVectors() with unchanged values clear the "has changed" flags of helPME. Then
        // convolveE() would use the old cachedInfluenceFunction_. Set a flag at each CPU entry point, so that
        // updateInfluenceFunction() builds the cache again. Do not clear cudaCpuInfluenceStale_: a CPU call with
        // a virial uses convolveEV(), which does not build the cache.
        if (cudaCpuInfluenceStale_) unitCellHasChanged_ = true;
        if (!cudaCpuBackendDeferred_) return;
        if (algorithmType_ == AlgorithmType::PME) {
            fftHelperA_ = FFTWWrapper<Real>(gridDimensionA_);
            fftHelperB_ = FFTWWrapper<Real>(gridDimensionB_);
            fftHelperC_ = FFTWWrapper<Real>(gridDimensionC_);
            workSpace1_ = helpme::vector<Complex>(cudaDeferredScratch_);
            workSpace2_ = helpme::vector<Complex>(cudaDeferredScratch_);
        }
        cudaCpuBackendDeferred_ = false;
        cudaDeferredScratch_ = 0;
    }

    // The patched header is also used for generic Real types.
    template <class Scalar = Real>
    typename std::enable_if<!std::is_same<Scalar, double>::value, bool>::type
    tryCudaPotential(int, bool, const RealMat &, const RealMat &, const RealMat &, int, bool, RealMat &, const RealMat &) {
        cudaRestoreCpuBackend();
        return false;
    }

    // Returns false, with the CPU back end ready, if helPME must do this call on the CPU.
    template <class Scalar = Real>
    typename std::enable_if<std::is_same<Scalar, double>::value, bool>::type
    tryCudaPotential(int sourceDegree, bool sourceShell, const RealMat &parameters, const RealMat &coords,
                     const RealMat &points, int probeDegree, bool probeShell, RealMat &potential, const RealMat &virial) {
        if (!cudaRequested() || algorithmType_ != AlgorithmType::PME || rPower_ != 1 ||
            virial.nRows() || virial.nCols() || numNodesA_ != 1 || numNodesB_ != 1 || numNodesC_ != 1 ||
            gridDimensionA_ < splineOrder_ || gridDimensionB_ < splineOrder_ || gridDimensionC_ < splineOrder_ ||
            coords.nRows() > static_cast<size_t>(std::numeric_limits<int>::max()) ||
            points.nRows() > static_cast<size_t>(std::numeric_limits<int>::max()) ||
            sourceDegree > 1 || probeDegree > 2 || !coords.nRows() || !points.nRows() ||
            // BSpline throws for these. The CPU path then reports it as for a CPU-only run.
            splineOrder_ - std::max(sourceDegree, probeDegree) < 2) {
            cudaRestoreCpuBackend();
            return false;
        }
        cudaCheckCompanion();

        const auto srcOrders = cudaDerivativeOrders(sourceDegree, sourceShell);
        const auto probeOrders = cudaDerivativeOrders(probeDegree, probeShell);
        const int nInput = static_cast<int>(srcOrders.size()) / 3;
        const int nOutput = static_cast<int>(probeOrders.size()) / 3;
        // As on the CPU path, the output matrix can have more columns than the request. MBX passes its N x 10
        // matrix for the six second derivatives.
        if (parameters.nRows() != coords.nRows() || parameters.nCols() < static_cast<size_t>(nInput))
            throw std::invalid_argument("MBX CUDA PME parameter matrix dimensions do not match the requested sources");
        if (potential.nRows() != points.nRows() || potential.nCols() < static_cast<size_t>(nOutput))
            throw std::invalid_argument("MBX CUDA PME potential matrix dimensions do not match the requested probes");

        const bool sameSites = coords[0] == points[0] && coords.nRows() == points.nRows();
        const CudaSplineTable &sources =
            cudaSourceSplines(coords, sameSites ? std::max(sourceDegree, probeDegree) : sourceDegree);
        CudaSplineTable otherProbes;
        if (!sameSites) otherProbes = makeCudaSplines(points, probeDegree);
        const CudaSplineTable &probes = sameSites ? sources : otherProbes;
        const int nSources = static_cast<int>(coords.nRows());
        const int nProbes = static_cast<int>(points.nRows());
        const auto fractionalParameters =
            cartesianTransform(sourceDegree, sourceShell, scaledRecVecs_.transpose(), parameters);
        // The device source stride is exactly nInput, even for padded helPME matrices.
        std::vector<Real> packed;
        const Real* input = fractionalParameters[0];
        if (fractionalParameters.nCols() != static_cast<size_t>(nInput)) {
            packed.resize(coords.nRows() * nInput);
            for (size_t i = 0; i < coords.nRows(); ++i)
                std::copy_n(fractionalParameters[i], nInput, packed.data() + i * nInput);
            input = packed.data();
        }
        RealMat delta(points.nRows(), nOutput);
        const auto key = cudaInfluenceKey();
        const RealVec &influence = cudaInfluenceFunction(key);
        mbx_gpu::potential({gridDimensionA_, gridDimensionB_, gridDimensionC_, splineOrder_}, {key, influence.data()},
                           {nSources, sources.degree, nInput, sources.starts.data(), sources.values.data(),
                            srcOrders.data(), sources.id},
                           input,
                           {nProbes, probes.degree, nOutput, probes.starts.data(), probes.values.data(),
                            probeOrders.data(), probes.id},
                           delta[0]);
        // As computePRecHelper: add the new terms to a copy of the supplied matrix in the fractional basis, then
        // add its Cartesian transform. cartesianTransform copies the columns after the request unchanged.
        auto fractionalPotential = potential.clone();
        for (size_t point = 0; point < points.nRows(); ++point) {
            Real *row = fractionalPotential[point];
            const Real *increment = delta[point];
            for (int component = 0; component < nOutput; ++component) row[component] += increment[component];
        }
        potential += cartesianTransform(probeDegree, probeShell, scaledRecVecs_, fractionalPotential);
        cudaCpuInfluenceStale_ = true;
        return true;
    }
