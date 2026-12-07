#include "guest_pme_cuda.h"

#include <cuda_runtime.h>
#include <cufft.h>

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mbx_gpu {
namespace {

thread_local bool enabled = false;
thread_local unsigned long long completed_calls = 0;

void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string("MBX CUDA PME: ") + operation + ": " + cudaGetErrorString(status));
}

void check_fft(cufftResult status, const char* operation) {
    if (status != CUFFT_SUCCESS)
        throw std::runtime_error(std::string("MBX CUDA PME: ") + operation +
                                 " failed with cuFFT status " + std::to_string(static_cast<int>(status)));
}

std::size_t product(std::size_t x, std::size_t y) {
    if (y && x > std::numeric_limits<std::size_t>::max() / y)
        throw std::overflow_error("MBX CUDA PME: mesh or site data exceed addressable memory");
    return x * y;
}

template<class T>
class Buffer {
    T* data_ = nullptr;
    std::size_t capacity_ = 0;

public:
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { if (data_) cudaFree(data_); }
    T* data() const { return data_; }

    void reserve(std::size_t n) {
        if (n <= capacity_) return;
        T* next = nullptr;
        check(cudaMalloc(reinterpret_cast<void**>(&next), product(n, sizeof(T))), "allocate device memory");
        if (data_) cudaFree(data_);
        data_ = next;
        capacity_ = n;
    }

    void upload(const T* host, std::size_t n) {
        reserve(n);
        if (n) check(cudaMemcpy(data_, host, product(n, sizeof(T)), cudaMemcpyHostToDevice), "upload");
    }
};

struct Plans {
    cufftHandle forward = 0;
    cufftHandle inverse = 0;
    int a = 0, b = 0, c = 0;
    ~Plans() {
        if (forward) cufftDestroy(forward);
        if (inverse) cufftDestroy(inverse);
    }
};

// Row membership depends only on integer spline starts. Each cell has a single
// writer which sums source contributions in site order, including overlapping
// supports. The result therefore does not depend on GPU scheduling.
struct RowLists {
    std::vector<int> saved_starts;
    int b = 0, c = 0, order = 0;
    Buffer<std::size_t> offsets;
    Buffer<int> members;

    void update(const Mesh& mesh, const Sites& sources) {
        const auto n = product(static_cast<std::size_t>(sources.count), 3);
        if (mesh.b == b && mesh.c == c && mesh.order == order && saved_starts.size() == n &&
            std::equal(saved_starts.begin(), saved_starts.end(), sources.starts)) return;
        const auto row_count = product(mesh.b, mesh.c);
        std::vector<std::size_t> boundary(row_count + 1, 0);
        const auto visit = [&](const auto& append) {
            for (int i = 0; i < sources.count; ++i) {
                const int* start = sources.starts + static_cast<std::size_t>(i) * 3;
                for (int dz = 0; dz < mesh.order; ++dz) {
                    const auto z = (static_cast<std::size_t>(start[2]) + dz) % mesh.c;
                    for (int dy = 0; dy < mesh.order; ++dy) {
                        const auto y = (static_cast<std::size_t>(start[1]) + dy) % mesh.b;
                        append(z * mesh.b + y, i);
                    }
                }
            }
        };
        const auto total = product(product(sources.count, mesh.order), mesh.order);
        visit([&](std::size_t row, int) { ++boundary[row + 1]; });
        for (std::size_t r = 0; r < row_count; ++r) boundary[r + 1] += boundary[r];
        auto cursor = boundary;
        std::vector<int> entries(total);
        visit([&](std::size_t row, int site) { entries[cursor[row]++] = site; });
        // Invalidate before the first upload so a failed call can be retried.
        order = 0;
        offsets.upload(boundary.data(), boundary.size());
        members.upload(entries.data(), entries.size());
        saved_starts.assign(sources.starts, sources.starts + n);
        b = mesh.b;
        c = mesh.c;
        order = mesh.order;
    }
};

struct DeviceSites {
    Buffer<int> starts, quanta;
    Buffer<double> splines;

    Sites load(const Mesh& mesh, const Sites& host) {
        const auto axes = product(host.count, 3);
        const auto rows = product(axes, static_cast<std::size_t>(host.degree) + 1);
        starts.upload(host.starts, axes);
        splines.upload(host.splines, product(rows, mesh.order));
        return with_orders(host, starts.data(), splines.data());
    }

    Sites with_orders(const Sites& host, const int* device_starts, const double* device_splines) {
        quanta.upload(host.quanta, product(host.components, 3));
        return {host.count, host.degree, host.components, device_starts, device_splines, quanta.data()};
    }
};

struct Influence {
    std::vector<double> saved;
    Buffer<double> values;
};

struct Workspace {
    explicit Workspace(int id) : device(id) {}
    int device;
    std::unique_ptr<Plans> plans;
    Buffer<double> real, parameters, output;
    Buffer<cufftDoubleComplex> frequency;
    RowLists rows;
    DeviceSites source, probe;
    // Keep two distinct influences (e.g. alternating cells) across System lifetimes.
    // Full value comparison catches changes to the geometry, Ewald parameters,
    // and the spline convention.
    Influence influence[2];
    unsigned replace = 0;

    void prepare(const Mesh& mesh, std::size_t real_count, std::size_t complex_count) {
        if (!plans || mesh.a != plans->a || mesh.b != plans->b || mesh.c != plans->c) {
            std::unique_ptr<Plans> next(new Plans);
            check_fft(cufftPlan3d(&next->forward, mesh.c, mesh.b, mesh.a, CUFFT_D2Z), "create forward plan");
            check_fft(cufftPlan3d(&next->inverse, mesh.c, mesh.b, mesh.a, CUFFT_Z2D), "create inverse plan");
            next->a = mesh.a;
            next->b = mesh.b;
            next->c = mesh.c;
            plans = std::move(next);
        }
        real.reserve(real_count);
        frequency.reserve(complex_count);
    }

    const double* load_influence(const double* host, std::size_t n) {
        const auto bytes = product(n, sizeof(double));
        for (const auto& entry : influence) {
            if (entry.saved.size() == n && std::memcmp(entry.saved.data(), host, bytes) == 0)
                return entry.values.data();
        }
        Influence& entry = influence[replace++ % 2];
        entry.saved.clear();
        entry.values.upload(host, n);
        entry.saved.assign(host, host + n);
        return entry.values.data();
    }
};

// Each host thread owns an independent workspace per selected CUDA device.
// Release CUDA resources in their creating device context at thread exit.
struct ReleaseWorkspace {
    void operator()(Workspace* ws) const noexcept {
        int previous;
        if (cudaGetDevice(&previous) != cudaSuccess) {
            delete ws;
            return;
        }
        const int device = ws->device;
        if (previous != device) cudaSetDevice(device);
        delete ws;
        if (previous != device) cudaSetDevice(previous);
    }
};

Workspace& current_workspace() {
    int device;
    check(cudaGetDevice(&device), "select device");
    thread_local std::vector<std::unique_ptr<Workspace, ReleaseWorkspace>> workspaces;
    for (auto& workspace : workspaces) if (workspace->device == device) return *workspace;
    std::unique_ptr<Workspace, ReleaseWorkspace> workspace(new Workspace(device));
    workspaces.push_back(std::move(workspace));
    return *workspaces.back();
}

void validate(const Mesh& mesh, const Sites& sites) {
    if (sites.count < 0 || sites.degree < 0 || sites.components <= 0 ||
        !sites.quanta || (sites.count && (!sites.splines || !sites.starts)))
        throw std::invalid_argument("MBX CUDA PME: incomplete spline description");
    for (std::size_t i = 0; i < product(sites.components, 3); ++i)
        if (sites.quanta[i] < 0 || sites.quanta[i] > sites.degree)
            throw std::invalid_argument("MBX CUDA PME: invalid spline derivative");
    const int dimensions[] = {mesh.a, mesh.b, mesh.c};
    for (std::size_t i = 0; i < product(sites.count, 3); ++i)
        if (sites.starts[i] < 0 || sites.starts[i] >= dimensions[i % 3])
            throw std::invalid_argument("MBX CUDA PME: spline starts outside the mesh");
}

__device__ const double* spline(const Sites& sites, int order, int site, int axis, int derivative) {
    const auto row = (static_cast<std::size_t>(site) * 3 + axis) * (sites.degree + 1u) + derivative;
    return sites.splines + row * order;
}

__device__ int offset(int point, int start, int dimension) {
    const int d = point - start;
    return d < 0 ? d + dimension : d;
}

__global__ void spread(Mesh mesh, Sites sites, const double* parameters,
                       const std::size_t* row_offset, const int* members, double* grid, std::size_t n) {
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<std::size_t>(blockDim.x) * gridDim.x) {
        const auto row = i / mesh.a;
        const int x = static_cast<int>(i % mesh.a);
        const int y = static_cast<int>(row % mesh.b);
        const int z = static_cast<int>(row / mesh.b);
        double sum = 0;
        for (auto entry = row_offset[row]; entry < row_offset[row + 1]; ++entry) {
            const int site = members[entry];
            const int* start = sites.starts + static_cast<std::size_t>(site) * 3;
            const int dx = offset(x, start[0], mesh.a);
            if (dx >= mesh.order) continue;
            const int dy = offset(y, start[1], mesh.b);
            const int dz = offset(z, start[2], mesh.c);
            for (int component = 0; component < sites.components; ++component) {
                const int* q = sites.quanta + static_cast<std::size_t>(component) * 3;
                const double value = parameters[static_cast<std::size_t>(site) * sites.components + component];
                sum += ((value * spline(sites, mesh.order, site, 2, q[2])[dz]) *
                        spline(sites, mesh.order, site, 1, q[1])[dy]) *
                       spline(sites, mesh.order, site, 0, q[0])[dx];
            }
        }
        grid[i] = sum;
    }
}

__global__ void convolve(Mesh mesh, const double* influence, cufftDoubleComplex* frequency, std::size_t n) {
    const int half_a = mesh.a / 2 + 1;
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<std::size_t>(blockDim.x) * gridDim.x) {
        if (i == 0) {
            frequency[0].x = frequency[0].y = 0;  // helPME excludes k=0 from the potential grid.
            continue;
        }
        const auto row = i / half_a;
        const auto x = i % half_a;
        const auto y = row % mesh.b;
        const auto z = row / mesh.b;
        double factor = influence[(y * half_a + x) * mesh.c + z];
        // helPME first inverts the complex C and B axes and finally applies
        // a 1D C2R in A. That last step discards the imaginary part of each
        // end plane. In a skew cell, raw influence factors at conjugate B,C
        // indices on these planes can differ. Project onto the same real
        // result explicitly, as required by the 3D cuFFT Z2D Hermitian input.
        if (x == 0 || (mesh.a % 2 == 0 && x == static_cast<unsigned>(mesh.a / 2))) {
            const auto mirror_y = y == 0 ? 0 : mesh.b - y;
            const auto mirror_z = z == 0 ? 0 : mesh.c - z;
            const double mirror = influence[(mirror_y * half_a + x) * mesh.c + mirror_z];
            factor = 0.5 * factor + 0.5 * mirror;
        }
        frequency[i].x *= factor;
        frequency[i].y *= factor;
    }
}

__global__ void gather(Mesh mesh, Sites sites, const double* grid, double* output, std::size_t n) {
    for (std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<std::size_t>(blockDim.x) * gridDim.x) {
        const int component = static_cast<int>(i % sites.components);
        const int site = static_cast<int>(i / sites.components);
        const int* start = sites.starts + static_cast<std::size_t>(site) * 3;
        const int* q = sites.quanta + static_cast<std::size_t>(component) * 3;
        const double* a = spline(sites, mesh.order, site, 0, q[0]);
        const double* b = spline(sites, mesh.order, site, 1, q[1]);
        const double* c = spline(sites, mesh.order, site, 2, q[2]);
        double sum = 0;
        for (int dz = 0; dz < mesh.order; ++dz) {
            const auto z = (static_cast<std::size_t>(start[2]) + dz) % mesh.c;
            for (int dy = 0; dy < mesh.order; ++dy) {
                const auto y = (static_cast<std::size_t>(start[1]) + dy) % mesh.b;
                const double* row = grid + (z * mesh.b + y) * mesh.a;
                for (int dx = 0; dx < mesh.order; ++dx) {
                    const auto x = (static_cast<std::size_t>(start[0]) + dx) % mesh.a;
                    sum += row[x] * a[dx] * b[dy] * c[dz];
                }
            }
        }
        output[i] = sum;
    }
}

constexpr int threads = 128;
int blocks(std::size_t n) {
    return static_cast<int>(std::min<std::size_t>(1 + (n - 1) / threads, 65535));
}

}  // namespace

void potential(const Mesh& mesh, const double* influence_yxz, const Sites& sources,
               const double* fractional_parameters, const Sites& probes, double* fractional_potential) {
    if (mesh.order <= 0 || mesh.a < mesh.order || mesh.b < mesh.order || mesh.c < mesh.order)
        throw std::invalid_argument("MBX CUDA PME: spline order must fit each grid dimension");
    validate(mesh, sources);
    validate(mesh, probes);
    if (!influence_yxz || (sources.count && !fractional_parameters) || (probes.count && !fractional_potential))
        throw std::invalid_argument("MBX CUDA PME: missing data");
    const auto output_count = product(probes.count, probes.components);
    if (!output_count) return;
    if (!sources.count) {
        std::fill_n(fractional_potential, output_count, 0.0);
        return;
    }
    const auto rows = product(mesh.b, mesh.c);
    const auto real_count = product(mesh.a, rows);
    const auto complex_count = product(mesh.a / 2 + 1, rows);
    Workspace& ws = current_workspace();
    ws.prepare(mesh, real_count, complex_count);
    const double* influence = ws.load_influence(influence_yxz, complex_count);
    ws.rows.update(mesh, sources);
    const auto src = ws.source.load(mesh, sources);
    const bool shared_table = sources.starts == probes.starts && sources.splines == probes.splines &&
                              sources.count == probes.count && sources.degree == probes.degree;
    const auto dst = shared_table ? ws.probe.with_orders(probes, src.starts, src.splines)
                                  : ws.probe.load(mesh, probes);
    ws.parameters.upload(fractional_parameters, product(sources.count, sources.components));
    ws.output.reserve(output_count);
    spread<<<blocks(real_count), threads>>>(mesh, src, ws.parameters.data(), ws.rows.offsets.data(),
                                            ws.rows.members.data(), ws.real.data(), real_count);
    check(cudaGetLastError(), "launch charge/multipole spread");
    check_fft(cufftExecD2Z(ws.plans->forward, ws.real.data(), ws.frequency.data()), "execute forward transform");
    convolve<<<blocks(complex_count), threads>>>(mesh, influence, ws.frequency.data(), complex_count);
    check(cudaGetLastError(), "launch reciprocal convolution");
    // Both FFTW and cuFFT are unnormalized in both directions.
    check_fft(cufftExecZ2D(ws.plans->inverse, ws.frequency.data(), ws.real.data()), "execute inverse transform");
    gather<<<blocks(output_count), threads>>>(mesh, dst, ws.real.data(), ws.output.data(), output_count);
    check(cudaGetLastError(), "launch potential gather");
    check(cudaMemcpy(fractional_potential, ws.output.data(), product(output_count, sizeof(double)),
                     cudaMemcpyDeviceToHost), "download site potentials");
    ++completed_calls;
}

}  // namespace mbx_gpu

extern "C" void mbx_gpu_pme_require_device() {
    int device;
    mbx_gpu::check(cudaGetDevice(&device), "locate a usable CUDA device");
    mbx_gpu::check(cudaFree(nullptr), "initialize CUDA context");
}

extern "C" int mbx_gpu_pme_set_enabled(int value) noexcept {
    const bool previous = mbx_gpu::enabled;
    mbx_gpu::enabled = value != 0;
    return previous;
}

extern "C" int mbx_gpu_pme_is_enabled() noexcept { return mbx_gpu::enabled; }
extern "C" unsigned long long mbx_gpu_pme_call_count() noexcept { return mbx_gpu::completed_calls; }