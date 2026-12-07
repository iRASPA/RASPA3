// Included in helPME's PMEInstance by prepare.py for MBX 1.4.0.
    // setLatticeVectors has already established the physical cell and the actual FFT dimensions.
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

    struct CudaSplineTable {
        std::vector<int> starts;
        std::vector<double> values;
        int count;
        int degree;
    };

    CudaSplineTable makeCudaSplines(const RealMat &points, int degree) const {
        const int count = static_cast<int>(points.nRows());
        const size_t axisSize = size_t(degree + 1) * splineOrder_;
        CudaSplineTable table{{}, {}, count, degree};
        table.starts.resize(size_t(count) * 3);
        table.values.resize(size_t(count) * 3 * axisSize);
#pragma omp parallel for num_threads(nThreads_)
        for (int i = 0; i < count; ++i) {
            const auto splines = makeBSplines(points[i], degree);
            const Spline *axes[] = {&std::get<0>(splines), &std::get<1>(splines), &std::get<2>(splines)};
            for (int axis = 0; axis < 3; ++axis) {
                const size_t offset = size_t(i) * 3 + axis;
                table.starts[offset] = axes[axis]->startingGridPoint();
                std::copy_n((*axes[axis])[0], axisSize, table.values.data() + offset * axisSize);
            }
        }
        return table;
    }

    std::vector<int> cudaDerivativeOrders(int degree, bool onlyShell) const {
        const int first = onlyShell ? nCartesian(degree - 1) : 0;
        std::vector<int> orders;
        orders.reserve(3 * (nCartesian(degree) - first));
        for (int i = first; i < nCartesian(degree); ++i)
            orders.insert(orders.end(), angMomIterator_[i].begin(), angMomIterator_[i].end());
        return orders;
    }

    // The patched header is also used by CPU-only callers and for generic Real types.
    template <class Scalar = Real>
    typename std::enable_if<!std::is_same<Scalar, double>::value, bool>::type
    tryCudaPotential(int, bool, const RealMat &, const RealMat &, const RealMat &, int, bool, RealMat &, const RealMat &) {
        return false;
    }

    template <class Scalar = Real>
    typename std::enable_if<std::is_same<Scalar, double>::value, bool>::type
    tryCudaPotential(int sourceDegree, bool sourceShell, const RealMat &parameters, const RealMat &coords,
                     const RealMat &points, int probeDegree, bool probeShell, RealMat &potential, const RealMat &virial) {
        if (!mbx_gpu_pme_is_enabled() || algorithmType_ != AlgorithmType::PME || rPower_ != 1 ||
            virial.nRows() || virial.nCols() || numNodesA_ != 1 || numNodesB_ != 1 || numNodesC_ != 1 ||
            gridDimensionA_ < splineOrder_ || gridDimensionB_ < splineOrder_ || gridDimensionC_ < splineOrder_ ||
            coords.nRows() > static_cast<size_t>(std::numeric_limits<int>::max()) ||
            points.nRows() > static_cast<size_t>(std::numeric_limits<int>::max()) ||
            sourceDegree > 1 || probeDegree > 2 || !coords.nRows() || !points.nRows())
            return false;

        const bool sameSites = coords[0] == points[0] && coords.nRows() == points.nRows();
        auto sources = makeCudaSplines(coords, sameSites ? std::max(sourceDegree, probeDegree) : sourceDegree);
        CudaSplineTable otherProbes{};
        if (!sameSites) otherProbes = makeCudaSplines(points, probeDegree);
        const CudaSplineTable &probes = sameSites ? sources : otherProbes;
        const auto srcOrders = cudaDerivativeOrders(sourceDegree, sourceShell);
        const auto probeOrders = cudaDerivativeOrders(probeDegree, probeShell);
        const int nInput = static_cast<int>(srcOrders.size()) / 3;
        const int nOutput = static_cast<int>(probeOrders.size()) / 3;
        // Native MBX reuses wider output matrices for single-shell derivatives.
        if (potential.nRows() == points.nRows() && potential.nCols() > nOutput) return false;
        if (potential.nRows() != points.nRows() || potential.nCols() != nOutput)
            throw std::invalid_argument("MBX CUDA PME potential matrix dimensions do not match the requested probes");
        const auto fractionalParameters =
            cartesianTransform(sourceDegree, sourceShell, scaledRecVecs_.transpose(), parameters);
        RealMat delta(points.nRows(), nOutput);
        updateInfluenceFunction();
        mbx_gpu::potential({gridDimensionA_, gridDimensionB_, gridDimensionC_, splineOrder_},
                           cachedInfluenceFunction_.data(),
                           {sources.count, sources.degree, nInput, sources.starts.data(), sources.values.data(), srcOrders.data()},
                           fractionalParameters[0],
                           {probes.count, probes.degree, nOutput, probes.starts.data(), probes.values.data(), probeOrders.data()},
                           delta[0]);
        // Match the upstream fractional accumulator, including a supplied nonzero output matrix.
        auto fractionalPotential = potential.clone();
        fractionalPotential += delta;
        potential += cartesianTransform(probeDegree, probeShell, scaledRecVecs_, fractionalPotential);
        return true;
    }
