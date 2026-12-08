// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme/dispersion. prepare_dispersion.py includes this file in the
// class body of helPME's PMEInstance in a working copy of MBX 1.4.0 (commit 0e01b75). helPME is distributed under the
// BSD 3-Clause license.
//
// The reciprocal energy of helPME is a quadratic form of the parameters that the sites spread on the mesh,
//     E = 1/2 sum_gh Q(g) K(g - h) Q(h) + z (sum_g Q(g))^2,
// with K the influence function on the mesh and z the term of m = 0 of an absolutely convergent kernel. These
// methods give the parts of it that the energy of a few moved sites needs (mc_dispersion.inc): the potential
// K * Q of a configuration, K itself, z, and the splines of a site. They are the steps of computePRec, for the
// conventional algorithm on one node.

    bool raspaMeshAvailable() const {
        return algorithmType_ == AlgorithmType::PME && numNodesA_ == 1 && numNodesB_ == 1 && numNodesC_ == 1 &&
               myGridDimensionA_ == gridDimensionA_ && myGridDimensionB_ == gridDimensionB_ &&
               myGridDimensionC_ == gridDimensionC_;
    }

    // The mesh (A, B, C) and the order of the splines. A mesh point (a, b, c) is element (c B + b) A + a.
    std::array<int, 4> raspaMeshShape() const {
        return {gridDimensionA_, gridDimensionB_, gridDimensionC_, splineOrder_};
    }

    // z: convolveE adds this times the squared sum of the mesh for a kernel that converges absolutely.
    Real raspaZeroTerm() {
        if (rPower_ <= 3) return 0;
        return scaleFactor_ * MY_PI * MY_SQRTPI * pow(kappa_, rPower_ - 3) /
               ((rPower_ - 3) * nonTemplateGammaComputer<Real>(rPower_) * cellVolume());
    }

    // The influence function is built when a setting or the cell 'has changed', which setup and setLatticeVectors
    // decide on each of their calls. An instance that is kept, and not set up again, would build it for every energy.
    void raspaInfluenceFunctionIsCurrent() {
        unitCellHasChanged_ = kappaHasChanged_ = reciprocalSumDimensionHasChanged_ = splineOrderHasChanged_ =
            scaleFactorHasChanged_ = numNodesHasChanged_ = algorithmHasChanged_ = false;
    }

    // The energy of computeERec, and the potential K * Q of these sites on the mesh.
    Real raspaMeshPotential(const RealMat &parameters, const RealMat &coordinates, std::vector<Real> &potential) {
        sanityChecks(0, parameters, coordinates);
        filterAtomsAndBuildSplineCache(0, coordinates);
        auto realGrid = spreadParameters(0, parameters);
        auto gridAddress = forwardTransform(realGrid);
        const Real energy = convolveE(gridAddress);
        const Real *grid = inverseTransform(gridAddress);
        potential.assign(grid, grid + size_t(gridDimensionA_) * gridDimensionB_ * gridDimensionC_);
        return energy;
    }

    // K: the potential of a unit parameter on mesh point (0, 0, 0).
    void raspaMeshKernel(std::vector<Real> &kernel) {
        updateAngMomIterator(0);
        Real *realGrid = reinterpret_cast<Real *>(workSpace1_.data());
        const size_t size = size_t(gridDimensionA_) * gridDimensionB_ * gridDimensionC_;
        std::fill(realGrid, realGrid + size, Real(0));
        realGrid[0] = 1;
        auto gridAddress = forwardTransform(realGrid);
        convolveE(gridAddress);
        const Real *grid = inverseTransform(gridAddress);
        kernel.assign(grid, grid + size);
    }

    // The first mesh point of each axis and the 'order' weights of the points that follow it (periodically).
    void raspaSiteSplines(const Real *point, int *start, Real *weights) const {
        const auto splines = makeBSplines(point, 0);
        const Spline *axes[] = {&std::get<0>(splines), &std::get<1>(splines), &std::get<2>(splines)};
        const int dimensions[] = {gridDimensionA_, gridDimensionB_, gridDimensionC_};
        for (int axis = 0; axis < 3; ++axis) {
            // (aCoord - floor(aCoord) can round up to exactly 1: the start is then the grid dimension)
            const int first = axes[axis]->startingGridPoint();
            start[axis] = ((first % dimensions[axis]) + dimensions[axis]) % dimensions[axis];
            std::copy_n((*axes[axis])[0], splineOrder_, weights + axis * splineOrder_);
        }
    }

