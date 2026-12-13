#pragma once

#include "device_workspace.cuh"
#include <algorithm>
#include <cmath>

// A cell stores an ordered bit set of source-site indices. Combining the adjacent
// cells lets the pair kernel skip distant sites without permuting source indices,
// reduction lanes, or the tensor rows subsequently used in the SCF matvec.
namespace periodic_cells {
struct Grid {
    int dims[3];
    int words;
    int count() const { return dims[0] * dims[1] * dims[2]; }
};

inline Grid gridFor(int n, const double* inverse, double cutoff, double maxCoordinate) {
    Grid grid{{1, 1, 1}, (n + 31) / 32};
    for (int k = 0; k < 3; ++k) {
        const double a = inverse[k], b = inverse[k+3], c = inverse[k+6];
        // Bounds the numerical error of differencing separately wrapped fractional
        // coordinates versus wrapping their difference in the exact image test.
        if (!(maxCoordinate * (std::abs(a)+std::abs(b)+std::abs(c)) <= 1.0e4)) return {{1,1,1}, grid.words};
        const double width = cutoff * std::sqrt(a*a+b*b+c*c) + 1.0e-8;
        grid.dims[k] = std::max(1, static_cast<int>(std::min(128.0, 1.0 / width)));
    }
    // Bound the two masks even for a single molecule in a large vacuum cell.
    while (grid.count() > n || static_cast<size_t>(grid.count())*grid.words > 1024*1024) {
        int* longest = std::max_element(grid.dims, grid.dims+3);
        if (*longest == 1) break;
        *longest = (*longest+1)/2;
    }
    return grid;
}

struct Inverse { double h[9]; };

__device__ inline int binOf(double u, int n) {
    const int index = static_cast<int>((u-floor(u))*n);
    // A tiny negative u may round to a wrapped fraction of exactly 1.
    return index < n ? index : n-1;
}

static __global__ void assign(int n, const double3* xyz, Inverse inv, Grid g, unsigned* sites, unsigned* members) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const double3 r = xyz[i];
    int index = 0;
    for (int k = 0; k < 3; ++k) {
        const double f = inv.h[k]*r.x + inv.h[k+3]*r.y + inv.h[k+6]*r.z;
        index = index*g.dims[k] + binOf(f, g.dims[k]);
    }
    sites[i] = index;
    atomicOr(members + index*g.words + (i >> 5), 1u << (i & 31));
}

__device__ inline int wrapBin(int x, int n) {
    return x < 0 ? x+n : x >= n ? x-n : x;
}

static __global__ void combine(int total, Grid g, const unsigned* members, unsigned* neighbors) {
    const int item = blockIdx.x * blockDim.x + threadIdx.x;
    if (item >= total) return;
    const int cell = item/g.words, word = item%g.words;
    const int cx = cell/(g.dims[1]*g.dims[2]), cy = cell/g.dims[2]%g.dims[1], cz = cell%g.dims[2];
    // In dimensions of size one or two visit each wrapped bin only once.
    unsigned bits = 0;
    for (int x = -int(g.dims[0] >= 3); x <= int(g.dims[0] >= 2); ++x)
        for (int y = -int(g.dims[1] >= 3); y <= int(g.dims[1] >= 2); ++y)
            for (int z = -int(g.dims[2] >= 3); z <= int(g.dims[2] >= 2); ++z) {
                const int other = (wrapBin(cx+x,g.dims[0])*g.dims[1]+wrapBin(cy+y,g.dims[1]))*g.dims[2]
                                  +wrapBin(cz+z,g.dims[2]);
                bits |= members[other*g.words+word];
            }
    neighbors[item] = bits;
}

struct Dense {
    __device__ bool includes(int, int) const { return true; }
};

struct View {
    const unsigned* siteBins{};
    const unsigned* neighbors{};
    int words{};
    __device__ bool includes(int i, int j) const {
        return neighbors[siteBins[i]*words + j/32] & (1u << (j%32));
    }
};

struct List {
    explicit List(const char* label) : label(label) {}
    const char* label;
    full_electrostatics::Buffer<unsigned> storage;
    unsigned long long builds{}, fallbacks{};

    View prepare(int n, const double3* xyz, const double* inverse, double cutoff, double maxCoordinate) {
        Grid g = gridFor(n, inverse, cutoff, maxCoordinate);
        if (*std::max_element(g.dims,g.dims+3) <= 3) {
            ++fallbacks;
            return {};
        }
        if (static_cast<size_t>(g.count())*g.words > 1024*1024) {
            ++fallbacks;
            return {};
        }
        const int total = g.count()*g.words;
        const size_t needed = static_cast<size_t>(n) + 2u*total;
        if (needed > storage.capacity) {
            unsigned* fresh = nullptr;
            const auto status = cudaMalloc(reinterpret_cast<void**>(&fresh), needed*sizeof(unsigned));
            if (status == cudaErrorMemoryAllocation) {
                cudaGetLastError();
                ++fallbacks;
                return {};
            }
            full_electrostatics::checkCuda(status, "allocate periodic real-space cell list");
            if (storage.p) cudaFree(storage.p);
            storage.p = fresh;
            storage.capacity = needed;
        }
        unsigned *sites = storage.p, *members = sites+n, *neighbors = members+total;
        Inverse inv;
        std::copy_n(inverse, 9, inv.h);
        full_electrostatics::checkCuda(cudaMemset(members, 0, total*sizeof(unsigned)), "clear periodic real-space cell list");
        assign<<<(n+127)/128,128>>>(n,xyz,inv,g,sites,members);
        combine<<<(total+127)/128,128>>>(total,g,members,neighbors);
        full_electrostatics::checkCuda(cudaGetLastError(), "build periodic real-space cell list");
        ++builds;
        return {sites,neighbors,g.words};
    }

    ~List() {
        const char* stats = std::getenv("MBX_GPU_PME_REUSE_STATS");
        if ((builds || fallbacks) && stats && std::strcmp(stats,"1") == 0)
            std::fprintf(stderr,"MBX_GPU_%s_CELL_STATS builds=%llu fallbacks=%llu\n", label, builds, fallbacks);
    }
};
}  // namespace periodic_cells
