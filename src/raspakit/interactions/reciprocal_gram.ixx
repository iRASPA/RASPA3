module;

export module interactions_reciprocal_gram;

import std;
import spatial_decomposition_device_context;
import spatial_decomposition_device_step;
import spatial_decomposition_settings;

namespace ReciprocalDetail
{
// Two floats per real component keep small force constants accurate even
// when cancellation against on-site terms is large. Strict math is required.
inline constexpr const char* gramSource = R"CLC(
DEVICE_FUNCTION float2 gramProduct(float2 sum, float x, float dx, float y, float dy)
{
  const float p = x*y;
  const float s = sum.x+p;
  const float t = s-sum.x;
  const float e = ((sum.x-(s-t))+(p-t)) + (sum.y + fma(x,y,-p) + x*dy + y*dx);
  const float hi = s+e;
  return FLOAT2(hi, (s-hi)+e);
}

KERNEL void reciprocalGram(GLOBAL const float4* RESTRICT waves, GLOBAL float4* RESTRICT matrix,
                           VALUE_ARG(uint,n), VALUE_ARG(uint,rows), VALUE_ARG(uint,first),
                           VALUE_ARG(uint,hermitian) KERNEL_INDEX_ARGS)
{
  const uint index = GLOBAL_ID();
  if (index >= n*n) return;
  const uint i = index / n, j = index % n;
  if (j > i) return;
  const float4 start = first ? FLOAT4(0.0f,0.0f,0.0f,0.0f) : matrix[index];
  float2 re = FLOAT2(start.x,start.z), im = FLOAT2(start.y,start.w);
  for (uint r = 0; r < rows; ++r)
  {
    const float4 a = waves[r*n+i], b = waves[r*n+j];
    re = gramProduct(re,a.x,a.z,b.x,b.z);
    re = gramProduct(re,a.y,a.w,b.y,b.w);
    if (hermitian && i != j)
    {
      im = gramProduct(im,a.y,a.w,b.x,b.z);
      im = gramProduct(im,-a.x,-a.z,b.y,b.w);
    }
  }
  matrix[index] = FLOAT4(re.x,im.x,re.y,im.y);
}
)CLC";

struct GramContext
{
  PairDevice kind;
  std::unique_ptr<DeviceContext> device;
  DeviceKernel kernel;

  explicit GramContext(PairDevice backend) : kind(backend), device(createDeviceContext(kind))
  {
    kernel = device->compileKernel("reciprocalGram", gramSource, DeviceMath::Strict, "reciprocalGram");
  }
};
}  // namespace ReciprocalDetail

// Batched sum of w v v*. The output stays on device across wave batches.
// Reuse the program and queue for every k point in a dispersion calculation.
export class ReciprocalGram
{
  using GramContext = ReciprocalDetail::GramContext;
  using Complex = std::complex<double>;
  using Entry = std::array<float, 4>;
  static constexpr std::uint32_t batch = 256;
  GramContext* context{};
  std::uint32_t n{}, hermitian{}, first{1};
  DeviceBufferOwner input{}, output{};
  std::vector<Entry> data;

  void flush()
  {
    if (data.empty()) return;
    auto& device = *context->device;
    device.write(input.get(), 0, data.size() * sizeof(Entry), data.data(), true);
    const auto count = static_cast<std::uint32_t>(data.size() / n);
    const DeviceArg args[] = {DeviceArg::of(input.get()), DeviceArg::of(output.get()), DeviceArg::value(n),
                              DeviceArg::value(count),    DeviceArg::value(first),     DeviceArg::value(hermitian)};
    device.launch(context->kernel, args, (std::size_t(n) * n + 63) / 64, 64);
    first = 0;
    data.clear();
  }

 public:
  ReciprocalGram(std::size_t dimension, bool complexResult) : hermitian(complexResult)
  {
    const char* value = std::getenv("RASPA_RECIPROCAL_DEVICE");
    if (!dimension || !value || !*value || std::string_view(value) == "CPU") return;
    const std::string_view name(value);
    PairDevice kind;
    if (name == "Metal")
      kind = PairDevice::Metal;
    else if (name == "CUDA")
      kind = PairDevice::CUDA;
    else if (name == "OpenCL")
      kind = PairDevice::OpenCL;
    else
      throw std::invalid_argument("RASPA_RECIPROCAL_DEVICE expects CPU, Metal, OpenCL or CUDA");
    if (dimension > 65535) throw std::length_error("Device reciprocal Hessian exceeds 32-bit indexing");
    n = static_cast<std::uint32_t>(dimension);
    thread_local std::unique_ptr<GramContext> cached;
    if (!cached || cached->kind != kind) cached = std::make_unique<GramContext>(kind);
    context = cached.get();
    data.reserve(batch * n);
    input.allocate(*context->device, batch * n * sizeof(Entry), DeviceMemory::Device);
    output.allocate(*context->device, dimension * dimension * sizeof(Entry), DeviceMemory::Device);
  }

  explicit operator bool() const { return context != nullptr; }

  void append(std::span<const Complex> row, double weight)
  {
    const double scale = std::sqrt(weight);
    for (auto v : row)
    {
      v *= scale;
      const float x = static_cast<float>(v.real()), y = static_cast<float>(v.imag());
      data.push_back({x, y, static_cast<float>(v.real() - double(x)), static_cast<float>(v.imag() - double(y))});
    }
    if (data.size() == batch * n) flush();
  }

  template <typename Add>
  void finish(Add add)
  {
    flush();
    if (first) return;
    data.resize(std::size_t(n) * n);
    context->device->read(output.get(), 0, data.size() * sizeof(Entry), data.data());
    context->device->finish();
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j)
      {
        const auto& v = data[i * n + j];
        add(i, j, Complex(double(v[0]) + double(v[2]), double(v[1]) + double(v[3])));
      }
  }
};
