// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme. CUDA companion library libmbx_guest_pme_cuda for the
// helPME bridge of a patched MBX 1.4.0. It spreads the site parameters onto the PME mesh, transforms the mesh
// with cuFFT, applies the reciprocal influence function, transforms back and interpolates the potential and
// its derivatives at the probe sites, all in double precision.
#define MBX_GPU_PME_COMPANION
#include "guest_pme_cuda.h"
#include "co2_spline_reuse.h"
#include "batched_induction_checks.h"
#include "induction_stream_overlap.h"
#include "molecular_pcg.h"
#include "full-electrostatics/pcg_iteration_graph.cuh"
#include "water_pair_reuse.h"

#include <cuda_runtime.h>
#include <cufft.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstring>
#include <cstdio>
#include <cstdlib>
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
std::atomic<unsigned long long> last_table_id{0};

// Optional counters are local to the host thread and never enter the MC acceptance path.
struct TransferStats {
    bool report = [] { const char* v = std::getenv("MBX_GPU_PME_REUSE_STATS"); return v && std::strcmp(v, "1") == 0; }();
    unsigned long long influence_hits{}, influence_uploads{}, table_hits{}, table_uploads{}, h2d_bytes{}, parameter_uploads{};
    ~TransferStats() {
        if (report && parameter_uploads)
            std::fprintf(stderr, "MBX_GPU_PME_REUSE_STATS influence_hits=%llu influence_uploads=%llu table_hits=%llu table_uploads=%llu parameter_uploads=%llu h2d_bytes=%llu\n",
                         influence_hits, influence_uploads, table_hits, table_uploads, parameter_uploads, h2d_bytes);
    }
};
thread_local TransferStats stats;

// The bridge asks for derivatives up to second order, that is at most nCartesian(2) = 10 components.
constexpr int max_components = 10;

// Below this element count the kernels use 32-bit index arithmetic. With at most 65535 blocks of 128
// threads, the grid stride is below 2^23, so i + stride stays below 2^31 + 2^23 < 2^32 and cannot wrap.
constexpr std::size_t index32_limit = 0x7fffffff;

void check(cudaError_t status, const char* operation) {
    if (status == cudaSuccess) return;
    // The runtime keeps the last error of this host thread until cudaGetLastError() reads it. Clear it here,
    // so that the launch checks of the next call do not report this error again.
    cudaGetLastError();
    throw std::runtime_error(std::string("MBX CUDA PME: ") + operation + ": " + cudaGetErrorString(status));
}

void check_fft(cufftResult status, const char* operation) {
    if (status == CUFFT_SUCCESS) return;
    cudaGetLastError();  // cuFFT can leave a runtime error record too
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
        if (n) {
            check(cudaMemcpy(data_, host, product(n, sizeof(T)), cudaMemcpyHostToDevice), "upload");
            if (stats.report) stats.h2d_bytes += n * sizeof(T);
        }
    }
};

// Device view of a spline table. The kernels receive it by value, so the derivative orders need no copy.
struct Table {
    int count, degree, components;
    const int* starts;
    const double* splines;
    int quanta[max_components][3];
};

Table view(const Sites& host, const int* device_starts, const double* device_splines) {
    Table table{host.count, host.degree, host.components, device_starts, device_splines, {}};
    for (int component = 0; component < host.components; ++component)
        for (int axis = 0; axis < 3; ++axis) table.quanta[component][axis] = host.quanta[component * 3 + axis];
    return table;
}

struct Plans {
    cufftHandle forward{}, inverse{};
    bool has_forward = false, has_inverse = false;
    int a = 0, b = 0, c = 0;
    Plans() = default;
    Plans(const Plans&) = delete;
    Plans& operator=(const Plans&) = delete;
    ~Plans() {
        if (has_forward) cufftDestroy(forward);
        if (has_inverse) cufftDestroy(inverse);
    }
};

// Row membership depends only on integer spline starts. Each cell has a single
// writer which sums source contributions in site order, including overlapping
// supports. The result therefore does not depend on GPU scheduling.
struct RowLists {
    std::vector<int> saved_starts;
    unsigned long long table = 0;  // table id of saved_starts, 0 if not known
    int count = -1, b = 0, c = 0, order = 0;
    Buffer<std::size_t> offsets;
    Buffer<int> members;

    void update(const Mesh& mesh, const Sites& sources) {
        const auto n = product(sources.count, 3);
        if (mesh.b == b && mesh.c == c && mesh.order == order && sources.count == count) {
            if (sources.table && sources.table == table) return;
            if (std::equal(saved_starts.begin(), saved_starts.end(), sources.starts)) {
                table = sources.table;  // same starts, so the lists also belong to this table
                return;
            }
        }
        const auto row_count = product(mesh.b, mesh.c);
        std::vector<std::size_t> boundary(row_count + 1, 0);
        const auto visit = [&](const auto& append) {
            for (int i = 0; i < sources.count; ++i) {
                const int* start = sources.starts + static_cast<std::size_t>(i) * 3;
                // 0 <= start < dimension and order <= dimension, so one subtraction wraps the index.
                for (int dz = 0; dz < mesh.order; ++dz) {
                    int z = start[2] + dz;
                    if (z >= mesh.c) z -= mesh.c;
                    const auto first = static_cast<std::size_t>(z) * mesh.b;
                    for (int dy = 0; dy < mesh.order; ++dy) {
                        int y = start[1] + dy;
                        if (y >= mesh.b) y -= mesh.b;
                        append(first + y, i);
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
        table = 0;
        count = -1;
        offsets.upload(boundary.data(), boundary.size());
        members.upload(entries.data(), entries.size());
        saved_starts.assign(sources.starts, sources.starts + n);
        b = mesh.b;
        c = mesh.c;
        order = mesh.order;
        count = sources.count;
        table = sources.table;
    }
};

struct DeviceSites {
    Buffer<int> starts;
    Buffer<double> splines;
    unsigned long long table = 0;  // table id of the device data, 0 if not known
    int loaded = 0, degree = -1, order = 0;

    Table load(const Mesh& mesh, const Sites& host) {
        const bool current = host.table && host.table == table && host.count <= loaded &&
                             host.degree == degree && mesh.order == order;
        if (!current) {
            table = 0;  // a failed upload must not be trusted later
            const auto axes = product(host.count, 3);
            const auto rows = product(axes, static_cast<std::size_t>(host.degree) + 1);
            starts.upload(host.starts, axes);
            splines.upload(host.splines, product(rows, mesh.order));
            loaded = host.count;
            degree = host.degree;
            order = mesh.order;
            table = host.table;
        }
        if (stats.report) ++(current ? stats.table_hits : stats.table_uploads);
        return view(host, starts.data(), splines.data());
    }
};

struct InfluenceSlot {
    InfluenceKey key{};
    bool valid = false;
    Buffer<double> values;
};

struct Workspace {
    explicit Workspace(int id) : device(id) {}
    int device;
    // Two systems of one input, or the old and the trial cell of a volume move, can alternate on one host
    // thread. Keep two meshes and two influence functions; replace the least recently used one.
    std::unique_ptr<Plans> plan_slots[2];
    unsigned plan_victim = 0;
    Plans* plans = nullptr;
    InfluenceSlot influence[2];
    unsigned influence_victim = 0;
    Buffer<double> real, parameters, output;
    Buffer<cufftDoubleComplex> frequency;
    RowLists rows;
    DeviceSites source, probe;

    void prepare(const Mesh& mesh, std::size_t real_count, std::size_t complex_count) {
        plans = nullptr;
        for (unsigned slot = 0; slot < 2; ++slot) {
            Plans* p = plan_slots[slot].get();
            if (p && p->a == mesh.a && p->b == mesh.b && p->c == mesh.c) {
                plans = p;
                plan_victim = 1 - slot;
            }
        }
        if (!plans) {
            const unsigned slot = plan_victim;
            plan_slots[slot].reset();  // release the old work area before cuFFT allocates a new one
            std::unique_ptr<Plans> next(new Plans);
            check_fft(cufftPlan3d(&next->forward, mesh.c, mesh.b, mesh.a, CUFFT_D2Z), "create forward plan");
            next->has_forward = true;
            check_fft(cufftPlan3d(&next->inverse, mesh.c, mesh.b, mesh.a, CUFFT_Z2D), "create inverse plan");
            next->has_inverse = true;
            next->a = mesh.a;
            next->b = mesh.b;
            next->c = mesh.c;
            plan_slots[slot] = std::move(next);
            plans = plan_slots[slot].get();
            plan_victim = 1 - slot;
        }
        real.reserve(real_count);
        frequency.reserve(complex_count);
    }

    // The key holds every input of the influence function, so a slot with the same key holds the same values.
    const double* load_influence(const Influence& host, std::size_t n) {
        for (unsigned slot = 0; slot < 2; ++slot) {
            if (influence[slot].valid && same_key(influence[slot].key, host.key)) {
                influence_victim = 1 - slot;
                if (stats.report) ++stats.influence_hits;
                return influence[slot].values.data();
            }
        }
        const unsigned slot = influence_victim;
        InfluenceSlot& entry = influence[slot];
        entry.valid = false;  // a failed upload must not leave the old key on new data
        entry.values.upload(host.values_yxz, n);
        if (stats.report) ++stats.influence_uploads;
        entry.key = host.key;
        entry.valid = true;
        influence_victim = 1 - slot;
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
    if (sites.count < 0 || sites.degree < 0 || sites.components <= 0 || sites.components > max_components ||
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

__device__ const double* spline(const Table& sites, int order, int site, int axis, int derivative) {
    const auto row = (static_cast<std::size_t>(site) * 3 + axis) * (sites.degree + 1u) + derivative;
    return sites.splines + row * order;
}

__device__ int offset(int point, int start, int dimension) {
    const int d = point - start;
    return d < 0 ? d + dimension : d;
}

// Index is unsigned for n <= index32_limit, else std::size_t. The kernels below select it.
template<class Index>
__device__ void spread_points(const Mesh& mesh, const Table& sites, const double* parameters,
                              const std::size_t* row_offset, const int* members, double* grid, Index n) {
    const Index a = mesh.a, b = mesh.b;
    for (Index i = static_cast<Index>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<Index>(blockDim.x) * gridDim.x) {
        const Index row = i / a;
        const int x = static_cast<int>(i - row * a);
        const Index zi = row / b;
        const int y = static_cast<int>(row - zi * b);
        const int z = static_cast<int>(zi);
        double sum = 0;
        for (auto entry = row_offset[row]; entry < row_offset[row + 1]; ++entry) {
            const int site = members[entry];
            const int* start = sites.starts + static_cast<std::size_t>(site) * 3;
            const int dx = offset(x, start[0], mesh.a);
            if (dx >= mesh.order) continue;
            const int dy = offset(y, start[1], mesh.b);
            const int dz = offset(z, start[2], mesh.c);
            for (int component = 0; component < sites.components; ++component) {
                const int* q = sites.quanta[component];
                const double value = parameters[static_cast<std::size_t>(site) * sites.components + component];
                sum += ((value * spline(sites, mesh.order, site, 2, q[2])[dz]) *
                        spline(sites, mesh.order, site, 1, q[1])[dy]) *
                       spline(sites, mesh.order, site, 0, q[0])[dx];
            }
        }
        grid[i] = sum;
    }
}

__global__ void spread(Mesh mesh, Table sites, const double* parameters,
                       const std::size_t* row_offset, const int* members, double* grid, std::size_t n) {
    if (n <= index32_limit)
        spread_points<unsigned>(mesh, sites, parameters, row_offset, members, grid, static_cast<unsigned>(n));
    else
        spread_points<std::size_t>(mesh, sites, parameters, row_offset, members, grid, n);
}

template<class Index>
__device__ void convolve_points(const Mesh& mesh, const double* influence, cufftDoubleComplex* frequency,
                                Index n) {
    const Index half_a = mesh.a / 2 + 1, b = mesh.b, c = mesh.c;
    const bool even_a = mesh.a % 2 == 0;
    const Index last_x = mesh.a / 2;
    for (Index i = static_cast<Index>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<Index>(blockDim.x) * gridDim.x) {
        if (i == 0) {
            frequency[0].x = frequency[0].y = 0;  // helPME excludes k=0 from the potential grid.
            continue;
        }
        const Index row = i / half_a;
        const Index x = i - row * half_a;
        const Index z = row / b;
        const Index y = row - z * b;
        double factor = influence[(y * half_a + x) * c + z];
        // helPME first inverts the complex C and B axes and finally applies
        // a 1D C2R in A. That last step discards the imaginary part of each
        // end plane. In a skew cell, raw influence factors at conjugate B,C
        // indices on these planes can differ. Project onto the same real
        // result explicitly, as required by the 3D cuFFT Z2D Hermitian input.
        if (x == 0 || (even_a && x == last_x)) {
            const Index mirror_y = y == 0 ? 0 : b - y;
            const Index mirror_z = z == 0 ? 0 : c - z;
            const double mirror = influence[(mirror_y * half_a + x) * c + mirror_z];
            factor = 0.5 * factor + 0.5 * mirror;
        }
        frequency[i].x *= factor;
        frequency[i].y *= factor;
    }
}

__global__ void convolve(Mesh mesh, const double* influence, cufftDoubleComplex* frequency, std::size_t n) {
    if (n <= index32_limit)
        convolve_points<unsigned>(mesh, influence, frequency, static_cast<unsigned>(n));
    else
        convolve_points<std::size_t>(mesh, influence, frequency, n);
}

template<class Index>
__device__ void gather_points(const Mesh& mesh, const Table& sites, const double* grid, double* output, Index n) {
    const Index components = sites.components;
    // start + d < 2 * dimension <= 2^32 - 2, so unsigned arithmetic and one subtraction wrap the index.
    const unsigned na = mesh.a, nb = mesh.b, nc = mesh.c;
    for (Index i = static_cast<Index>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += static_cast<Index>(blockDim.x) * gridDim.x) {
        const Index site_index = i / components;
        const int component = static_cast<int>(i - site_index * components);
        const int site = static_cast<int>(site_index);
        const int* start = sites.starts + static_cast<std::size_t>(site) * 3;
        const int* q = sites.quanta[component];
        const double* a = spline(sites, mesh.order, site, 0, q[0]);
        const double* b = spline(sites, mesh.order, site, 1, q[1]);
        const double* c = spline(sites, mesh.order, site, 2, q[2]);
        double sum = 0;
        for (int dz = 0; dz < mesh.order; ++dz) {
            unsigned z = static_cast<unsigned>(start[2]) + dz;
            if (z >= nc) z -= nc;
            for (int dy = 0; dy < mesh.order; ++dy) {
                unsigned y = static_cast<unsigned>(start[1]) + dy;
                if (y >= nb) y -= nb;
                const double* row = grid + (static_cast<std::size_t>(z) * nb + y) * na;
                for (int dx = 0; dx < mesh.order; ++dx) {
                    unsigned x = static_cast<unsigned>(start[0]) + dx;
                    if (x >= na) x -= na;
                    sum += row[x] * a[dx] * b[dy] * c[dz];
                }
            }
        }
        output[i] = sum;
    }
}

__global__ void gather(Mesh mesh, Table sites, const double* grid, double* output, std::size_t n) {
    if (n <= index32_limit)
        gather_points<unsigned>(mesh, sites, grid, output, static_cast<unsigned>(n));
    else
        gather_points<std::size_t>(mesh, sites, grid, output, n);
}

constexpr int threads = 128;
int blocks(std::size_t n) {
    return static_cast<int>(std::min<std::size_t>(1 + (n - 1) / threads, 65535));
}

}  // namespace

void add_completed_call() noexcept { ++completed_calls; }

inline namespace v2 {

unsigned long long new_table_id() noexcept { return ++last_table_id; }

void potential(const Mesh& mesh, const Influence& influence, const Sites& sources,
               const double* fractional_parameters, const Sites& probes, double* fractional_potential) {
    if (mesh.order <= 0 || mesh.a < mesh.order || mesh.b < mesh.order || mesh.c < mesh.order)
        throw std::invalid_argument("MBX CUDA PME: spline order must fit each grid dimension");
    const InfluenceKey& key = influence.key;
    if (key.a != mesh.a || key.b != mesh.b || key.c != mesh.c || key.order != mesh.order || key.power != 1)
        throw std::invalid_argument("MBX CUDA PME: influence key does not match the mesh");
    validate(mesh, sources);
    validate(mesh, probes);
    if (!influence.values_yxz || (sources.count && !fractional_parameters) ||
        (probes.count && !fractional_potential))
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
    // Discard an error record that earlier CUDA calls of this thread left behind. The checks below then
    // report only errors of this call.
    cudaGetLastError();
    ws.prepare(mesh, real_count, complex_count);
    const double* influence_device = ws.load_influence(influence, complex_count);
    ws.rows.update(mesh, sources);
    const Table src = ws.source.load(mesh, sources);
    const bool shared_table = sources.starts == probes.starts && sources.splines == probes.splines &&
                              sources.count == probes.count && sources.degree == probes.degree;
    const Table dst = shared_table ? view(probes, src.starts, src.splines) : ws.probe.load(mesh, probes);
    ws.parameters.upload(fractional_parameters, product(sources.count, sources.components));
    if (stats.report) ++stats.parameter_uploads;
    ws.output.reserve(output_count);
    spread<<<blocks(real_count), threads>>>(mesh, src, ws.parameters.data(), ws.rows.offsets.data(),
                                            ws.rows.members.data(), ws.real.data(), real_count);
    check(cudaGetLastError(), "launch charge/multipole spread");
    check_fft(cufftExecD2Z(ws.plans->forward, ws.real.data(), ws.frequency.data()), "execute forward transform");
    convolve<<<blocks(complex_count), threads>>>(mesh, influence_device, ws.frequency.data(), complex_count);
    check(cudaGetLastError(), "launch reciprocal convolution");
    // Both FFTW and cuFFT are unnormalized in both directions.
    check_fft(cufftExecZ2D(ws.plans->inverse, ws.frequency.data(), ws.real.data()), "execute inverse transform");
    gather<<<blocks(output_count), threads>>>(mesh, dst, ws.real.data(), ws.output.data(), output_count);
    check(cudaGetLastError(), "launch potential gather");
    // Kernel and cuFFT errors occur asynchronously. Wait here, so that they are reported for this call.
    check(cudaStreamSynchronize(0), "run spread, FFT, convolution and gather on the device");
    check(cudaMemcpy(fractional_potential, ws.output.data(), product(output_count, sizeof(double)),
                     cudaMemcpyDeviceToHost), "download site potentials");
    ++completed_calls;
}

}  // namespace v2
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

extern "C" int mbx_gpu_set_water_permanent_reuse(int value) noexcept {
    const bool previous = mbx_gpu::reuseWaterPermanent;
    mbx_gpu::reuseWaterPermanent = value != 0;
    return previous;
}
extern "C" int mbx_gpu_set_water_pair_reuse(int value) noexcept {
    const bool previous = mbx_gpu::reuseWaterPairTensors;
    mbx_gpu::reuseWaterPairTensors = value != 0;
    return previous;
}
extern "C" int mbx_gpu_pme_set_trial_pcg(int flags) noexcept {
    const int old = int(mbx_gpu::fp32DefectCorrection) | (int(mbx_gpu::hylleraasEnergy) << 1);
    mbx_gpu::fp32DefectCorrection = flags & 1;
    mbx_gpu::hylleraasEnergy = flags & 2;
    mbx_gpu::lastTrialPCG = {};
    return old;
}

extern "C" void mbx_gpu_pme_get_trial_pcg(MBXPcgTrialDiagnostics* result) noexcept {
    if (result) *result = mbx_gpu::lastTrialPCG;
}

extern "C" int mbx_gpu_pme_set_molecular_pcg(int enabled) noexcept {
    const bool saved = mbx_gpu::molecularPCG;
    mbx_gpu::molecularPCG = enabled != 0;
    return saved;
}

extern "C" unsigned long long mbx_gpu_pme_induction_stream_overlap_calls() noexcept {
    return mbx_gpu::inductionStreamOverlapCalls;
}

extern "C" int mbx_gpu_pme_set_pcg_graph(int enabled) noexcept {
    const int previous=pcg_graph::graphOverride;
    pcg_graph::graphOverride=enabled;
    return previous;
}
extern "C" int mbx_gpu_pme_set_pcg_graph_reuse(int enabled) noexcept {
    const int previous=pcg_graph::reuseOverride;
    pcg_graph::reuseOverride=enabled;
    return previous;
}
extern "C" int mbx_gpu_pme_set_pcg_poll_interval(int interval) noexcept {
    const int previous=pcg_graph::pollOverride;
    pcg_graph::pollOverride=interval;
    return previous;
}

extern "C" int mbx_gpu_pme_set_induction_stream_overlap(int enabled) noexcept {
    const bool previous=mbx_gpu::inductionStreamOverlap;
    mbx_gpu::inductionStreamOverlap=enabled!=0;
    return previous;
}

extern "C" int mbx_gpu_pme_set_induction_geometry_guess(int enabled) noexcept {
    const bool saved = mbx_gpu::inductionGeometryGuess;
    mbx_gpu::inductionGeometryGuess = enabled != 0;
    return saved;
}

extern "C" int mbx_gpu_pme_set_batched_induction_checks(int enabled) noexcept {
    const bool saved = mbx_gpu::batchInductionChecks;
    mbx_gpu::batchInductionChecks = enabled != 0;
    return saved;
}

extern "C" int mbx_gpu_pme_set_co2_spline_reuse(int requested) noexcept {
    return mbx_gpu::setCO2SplineReuse(requested);
}

extern "C" int mbx_gpu_pme_is_enabled() noexcept { return mbx_gpu::enabled; }
extern "C" unsigned long long mbx_gpu_pme_call_count() noexcept { return mbx_gpu::completed_calls; }
extern "C" int mbx_gpu_pme_library_version() noexcept { return MBX_GPU_PME_ABI_VERSION; }

extern "C" void mbx_gpu_full_scf_counters(unsigned long long* solves, unsigned long long* iterations) noexcept {
    *solves = mbx_gpu::completedFullSCFSolves;
    *iterations = mbx_gpu::completedFullSCFIterations;
}

extern "C" unsigned long long mbx_gpu_pme_molecular_pcg_calls() noexcept {
    return mbx_gpu::completedMolecularPCGCalls;
}

namespace {
thread_local int influenceLayoutOverride = -1;
}
extern "C" int mbx_gpu_set_influence_layout(int value) noexcept {
    const int previous = influenceLayoutOverride;
    influenceLayoutOverride = value;
    return previous;
}
extern "C" int mbx_gpu_get_influence_layout() noexcept {
    if (influenceLayoutOverride >= 0) return influenceLayoutOverride;
    static const bool enabled = [] {
        const char* value = std::getenv("MBX_GPU_PRELAYOUT_INFLUENCE");
        return value && value[0]=='1' && !value[1];
    }();
    return int(enabled);
}
namespace {
thread_local int waterDampingOverride = -1;
}
extern "C" int mbx_gpu_set_water_damping_table(int value) noexcept {
    const int previous = waterDampingOverride;
    waterDampingOverride = value;
    return previous;
}
extern "C" int mbx_gpu_get_water_damping_table() noexcept {
    if (waterDampingOverride >= 0) return waterDampingOverride;
    static const bool enabled = [] {
        const char* value = std::getenv("MBX_GPU_WATER_DAMPING_TABLE");
        return value && value[0]=='1' && !value[1];
    }();
    return int(enabled);
}
