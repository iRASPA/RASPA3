// Included in helPME's PMEInstance by prepare.py for MBX 1.4.0.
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
