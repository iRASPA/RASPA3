module;

module pacman_charge;

import std;

import available_cores;
import double3;
import double3x3;
import finite_value;
import stringutils;
import atom;
import forcefield;
import simulationbox;

#ifdef BLAS_ILP64
using BlasInt = long long;
#else
using BlasInt = int;
#endif

extern "C"
{
  void sgemm_(const char *transa, const char *transb, const BlasInt *m, const BlasInt *n, const BlasInt *k,
              const float *alpha, const float *a, const BlasInt *lda, const float *b, const BlasInt *ldb,
              const float *beta, float *c, const BlasInt *ldc);

  extern const unsigned char raspa_pacman_ddec6_blob[];
  extern const std::size_t raspa_pacman_ddec6_blob_size;
  extern const unsigned char raspa_pacman_bader_blob[];
  extern const std::size_t raspa_pacman_bader_blob_size;
  extern const unsigned char raspa_pacman_cm5_blob[];
  extern const std::size_t raspa_pacman_cm5_blob_size;
  extern const unsigned char raspa_pacman_repeat_blob[];
  extern const std::size_t raspa_pacman_repeat_blob_size;
}

namespace
{
constexpr std::size_t kAtomFeatureInputDim = 104;  // 101 one-hot element slots (0..100) + 3 fractional coords
constexpr std::size_t kEdgeFeatureInputDim = 31;   // Gaussian distance basis: 0.0 .. 6.0 A in 0.2 A steps
constexpr std::size_t kHiddenDim = 128;
constexpr std::size_t kNumGraphConvLayers = 8;
constexpr std::size_t kMaxNeighbors = 200;
constexpr double kCutoffRadius = 6.0;
constexpr float kLeakyReluSlope = 0.2f;
constexpr std::size_t kMaxStructureCacheEntries = 32;
constexpr std::size_t kMaxCachedStructureAtoms = 65536;
constexpr std::size_t kConvAtomChunkSize = 256;
constexpr std::size_t kEdgeMlpChunkTarget = 65536;

struct LinearLayer
{
  std::size_t inFeatures{};
  std::size_t outFeatures{};
  std::vector<float> weightT{};  // stored row-major as [inFeatures, outFeatures]
  std::vector<float> bias{};
};

struct BatchNormLayer
{
  std::size_t channels{};
  std::vector<float> scale{};
  std::vector<float> shift{};
};

struct GraphConvWeights
{
  LinearLayer phiE0Node;  // 128 -> 256 ([W_src | W_dst] packed, bias = [b_phiE0 | 0])
  LinearLayer phiE0Edge;  // 128 -> 128 (W_edge, zero bias)
  LinearLayer phiE2;      // 128 -> 128
  LinearLayer phiE4;      // 128 -> 128
  LinearLayer phiV0Atom;  // 128 -> 128 (W_atom, bias = b_phiV0)
  LinearLayer phiV0Rho;   // 128 -> 128 (W_rho, zero bias)
  LinearLayer phiV2;      // 128 -> 128
  LinearLayer phiV4;      // 128 -> 128 (with bnV folded in)
};

struct SemiFullGNWeights
{
  double normalizerMean{};
  double normalizerStd{};
  LinearLayer nodeEmbedding;  // 104 -> 128
  LinearLayer edgeEmbedding;  // 31 -> 128
  std::array<GraphConvWeights, kNumGraphConvLayers> convs{};
  LinearLayer nbrEmbAtom;    // 128 -> 128 (first half of atomNbrFeaEmbedding, with bias)
  LinearLayer nbrEmbRho;     // 128 -> 128 (second half of atomNbrFeaEmbedding, zero bias)
  LinearLayer phiPosLinear;  // 128 -> 512 (with z=0 feature_embedding bias and phiPosBn folded in)
  LinearLayer conv0;         // (64 * 3) -> 512 (with conv1Bn folded in)
  LinearLayer conv3;         // (512 * 3) -> 512 (with conv4Bn folded in)
  LinearLayer conv6;         // (512 * 3) -> 256
  LinearLayer conv8;         // (256 * 3) -> 256
  LinearLayer conv10;        // (256 * 4) -> 1
};

void foldBatchNormIntoLinear(LinearLayer &linear, const BatchNormLayer &bn)
{
  const std::size_t inDim = linear.inFeatures;
  const std::size_t outDim = linear.outFeatures;
  for (std::size_t i = 0; i < inDim; ++i)
  {
    float *row = linear.weightT.data() + i * outDim;
    for (std::size_t o = 0; o < outDim; ++o)
    {
      row[o] *= bn.scale[o];
    }
  }
  for (std::size_t o = 0; o < outDim; ++o)
  {
    linear.bias[o] = linear.bias[o] * bn.scale[o] + bn.shift[o];
  }
}

void splitTwoWayLinear(const LinearLayer &full, LinearLayer &first, LinearLayer &second)
{
  const std::size_t halfIn = full.inFeatures / 2;
  const std::size_t outDim = full.outFeatures;

  first.inFeatures = halfIn;
  first.outFeatures = outDim;
  first.weightT.assign(full.weightT.begin(), full.weightT.begin() + static_cast<std::ptrdiff_t>(halfIn * outDim));
  first.bias = full.bias;

  second.inFeatures = halfIn;
  second.outFeatures = outDim;
  second.weightT.assign(full.weightT.begin() + static_cast<std::ptrdiff_t>(halfIn * outDim), full.weightT.end());
  second.bias.assign(outDim, 0.0f);
}

void splitPhiE0Linear(const LinearLayer &phiE0, LinearLayer &nodePacked, LinearLayer &edgePart)
{
  // Pack W_src (rows 0..127) and W_dst (rows 128..255) horizontally into [128, 256] so a single N x 128 x 256
  // GEMM computes [W_src * a_i + b | W_dst * a_i] for all unit-cell atoms at once.
  nodePacked.inFeatures = kHiddenDim;
  nodePacked.outFeatures = 2 * kHiddenDim;
  nodePacked.weightT.resize(kHiddenDim * 2 * kHiddenDim);
  for (std::size_t r = 0; r < kHiddenDim; ++r)
  {
    const float *srcRow = phiE0.weightT.data() + r * kHiddenDim;
    const float *dstRow = phiE0.weightT.data() + (kHiddenDim + r) * kHiddenDim;
    float *packedRow = nodePacked.weightT.data() + r * (2 * kHiddenDim);
    std::copy_n(srcRow, kHiddenDim, packedRow);
    std::copy_n(dstRow, kHiddenDim, packedRow + kHiddenDim);
  }
  nodePacked.bias.assign(2 * kHiddenDim, 0.0f);
  std::copy_n(phiE0.bias.data(), kHiddenDim, nodePacked.bias.data());

  edgePart.inFeatures = kHiddenDim;
  edgePart.outFeatures = kHiddenDim;
  edgePart.weightT.assign(phiE0.weightT.begin() + static_cast<std::ptrdiff_t>(2 * kHiddenDim * kHiddenDim),
                          phiE0.weightT.end());
  edgePart.bias.assign(kHiddenDim, 0.0f);
}

class BinaryReader
{
 public:
  BinaryReader(const unsigned char *data, std::size_t size) : data_(data), size_(size) {}

  void expectMagic(std::string_view magic)
  {
    if (offset_ + magic.size() > size_)
    {
      throw std::runtime_error("[PACMAN]: truncated model weight blob (missing header)\n");
    }
    for (std::size_t i = 0; i < magic.size(); ++i)
    {
      if (data_[offset_ + i] != static_cast<unsigned char>(magic[i]))
      {
        throw std::runtime_error("[PACMAN]: invalid model weight header\n");
      }
    }
    offset_ += magic.size();
  }

  double readFloat64LE()
  {
    if (offset_ + 8 > size_)
    {
      throw std::runtime_error("[PACMAN]: truncated model weight blob (float64)\n");
    }
    std::uint64_t bits = 0;
    for (std::size_t b = 0; b < 8; ++b)
    {
      bits |= static_cast<std::uint64_t>(data_[offset_ + b]) << (8u * b);
    }
    offset_ += 8;
    return std::bit_cast<double>(bits);
  }

  float readFloat32LE()
  {
    if (offset_ + 4 > size_)
    {
      throw std::runtime_error("[PACMAN]: truncated model weight blob (float32)\n");
    }
    std::uint32_t bits = 0;
    for (std::size_t b = 0; b < 4; ++b)
    {
      bits |= static_cast<std::uint32_t>(data_[offset_ + b]) << (8u * b);
    }
    offset_ += 4;
    return std::bit_cast<float>(bits);
  }

  std::int16_t readInt16LE()
  {
    if (offset_ + 2 > size_)
    {
      throw std::runtime_error("[PACMAN]: truncated model weight blob (int16)\n");
    }
    const std::uint16_t bits =
        static_cast<std::uint16_t>(static_cast<std::uint16_t>(data_[offset_]) |
                                   static_cast<std::uint16_t>(static_cast<std::uint16_t>(data_[offset_ + 1]) << 8u));
    offset_ += 2;
    return std::bit_cast<std::int16_t>(bits);
  }

  LinearLayer readQuantLinear(std::size_t inFeatures, std::size_t outFeatures)
  {
    LinearLayer layer;
    layer.inFeatures = inFeatures;
    layer.outFeatures = outFeatures;
    std::vector<float> scales(outFeatures);
    for (std::size_t o = 0; o < outFeatures; ++o)
    {
      scales[o] = readFloat32LE();
    }
    layer.weightT.resize(inFeatures * outFeatures);
    for (std::size_t i = 0; i < inFeatures; ++i)
    {
      float *row = layer.weightT.data() + i * outFeatures;
      for (std::size_t o = 0; o < outFeatures; ++o)
      {
        row[o] = static_cast<float>(readInt16LE()) * scales[o];
      }
    }
    layer.bias.resize(outFeatures);
    for (std::size_t o = 0; o < outFeatures; ++o)
    {
      layer.bias[o] = readFloat32LE();
    }
    return layer;
  }

  BatchNormLayer readBatchNorm(std::size_t channels)
  {
    BatchNormLayer bn;
    bn.channels = channels;
    bn.scale.resize(channels);
    bn.shift.resize(channels);
    for (std::size_t c = 0; c < channels; ++c)
    {
      bn.scale[c] = readFloat32LE();
    }
    for (std::size_t c = 0; c < channels; ++c)
    {
      bn.shift[c] = readFloat32LE();
    }
    return bn;
  }

  std::size_t remaining() const { return size_ - offset_; }

 private:
  const unsigned char *data_{nullptr};
  std::size_t size_{0};
  std::size_t offset_{0};
};

SemiFullGNWeights loadWeights(PACMANCharge::Model model)
{
  const unsigned char *blob = nullptr;
  std::size_t blobSize = 0;
  switch (model)
  {
    case PACMANCharge::Model::DDEC6:
      blob = raspa_pacman_ddec6_blob;
      blobSize = raspa_pacman_ddec6_blob_size;
      break;
    case PACMANCharge::Model::Bader:
      blob = raspa_pacman_bader_blob;
      blobSize = raspa_pacman_bader_blob_size;
      break;
    case PACMANCharge::Model::CM5:
      blob = raspa_pacman_cm5_blob;
      blobSize = raspa_pacman_cm5_blob_size;
      break;
    case PACMANCharge::Model::REPEAT:
      blob = raspa_pacman_repeat_blob;
      blobSize = raspa_pacman_repeat_blob_size;
      break;
  }

  BinaryReader reader(blob, blobSize);
  reader.expectMagic("PACMAN01");

  SemiFullGNWeights w;
  w.normalizerMean = reader.readFloat64LE();
  w.normalizerStd = reader.readFloat64LE();
  w.nodeEmbedding = reader.readQuantLinear(kAtomFeatureInputDim, kHiddenDim);
  w.edgeEmbedding = reader.readQuantLinear(kEdgeFeatureInputDim, kHiddenDim);

  for (std::size_t l = 0; l < kNumGraphConvLayers; ++l)
  {
    const LinearLayer phiE0 = reader.readQuantLinear(3 * kHiddenDim, kHiddenDim);
    splitPhiE0Linear(phiE0, w.convs[l].phiE0Node, w.convs[l].phiE0Edge);
    w.convs[l].phiE2 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].phiE4 = reader.readQuantLinear(kHiddenDim, kHiddenDim);

    const LinearLayer phiV0 = reader.readQuantLinear(2 * kHiddenDim, kHiddenDim);
    splitTwoWayLinear(phiV0, w.convs[l].phiV0Atom, w.convs[l].phiV0Rho);
    w.convs[l].phiV2 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].phiV4 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    const BatchNormLayer bnV = reader.readBatchNorm(kHiddenDim);
    foldBatchNormIntoLinear(w.convs[l].phiV4, bnV);
  }

  const LinearLayer atomNbrFeaEmbedding = reader.readQuantLinear(2 * kHiddenDim, kHiddenDim);
  splitTwoWayLinear(atomNbrFeaEmbedding, w.nbrEmbAtom, w.nbrEmbRho);

  w.phiPosLinear = reader.readQuantLinear(kHiddenDim, 512);
  const BatchNormLayer phiPosBn = reader.readBatchNorm(512);
  foldBatchNormIntoLinear(w.phiPosLinear, phiPosBn);

  w.conv0 = reader.readQuantLinear(64 * 3, 512);
  const BatchNormLayer conv1Bn = reader.readBatchNorm(512);
  foldBatchNormIntoLinear(w.conv0, conv1Bn);

  w.conv3 = reader.readQuantLinear(512 * 3, 512);
  const BatchNormLayer conv4Bn = reader.readBatchNorm(512);
  foldBatchNormIntoLinear(w.conv3, conv4Bn);

  w.conv6 = reader.readQuantLinear(512 * 3, 256);
  w.conv8 = reader.readQuantLinear(256 * 3, 256);
  w.conv10 = reader.readQuantLinear(256 * 4, 1);

  if (reader.remaining() != 0)
  {
    throw std::runtime_error("[PACMAN]: unexpected trailing bytes in model weight blob\n");
  }
  return w;
}

const SemiFullGNWeights &cachedWeights(PACMANCharge::Model model)
{
  // Unpacked and BatchNorm-folded once per requested model and reused across subsequent CIF reads.
  switch (model)
  {
    case PACMANCharge::Model::DDEC6:
    {
      static const SemiFullGNWeights weights = loadWeights(PACMANCharge::Model::DDEC6);
      return weights;
    }
    case PACMANCharge::Model::Bader:
    {
      static const SemiFullGNWeights weights = loadWeights(PACMANCharge::Model::Bader);
      return weights;
    }
    case PACMANCharge::Model::CM5:
    {
      static const SemiFullGNWeights weights = loadWeights(PACMANCharge::Model::CM5);
      return weights;
    }
    case PACMANCharge::Model::REPEAT:
    {
      static const SemiFullGNWeights weights = loadWeights(PACMANCharge::Model::REPEAT);
      return weights;
    }
  }
  throw std::runtime_error("[PACMAN]: unknown model\n");
}

// Lightweight scoped worker team spawned at most once per PACMAN inference call and reused across stages.
class ScopedParallelTeam
{
 public:
  explicit ScopedParallelTeam(std::size_t requestedThreads)
      : numThreads_(std::max<std::size_t>(1, requestedThreads)), startSignals_(numThreads_ > 1 ? numThreads_ - 1 : 0)
  {
    if (numThreads_ <= 1) return;
    workers_.reserve(numThreads_ - 1);
    try
    {
      for (std::size_t wIdx = 0; wIdx < numThreads_ - 1; ++wIdx)
      {
        workers_.emplace_back(
            [this, wIdx]()
            {
              const std::size_t tid = wIdx + 1;
              while (true)
              {
                startSignals_[wIdx].sem.acquire();
                if (stop_.load(std::memory_order_acquire)) break;
                try
                {
                  (*currentTask_)(tid, numThreads_);
                }
                catch (...)
                {
                  std::scoped_lock lock(errorMutex_);
                  if (!firstError_) firstError_ = std::current_exception();
                }
                if (pendingWorkers_.fetch_sub(1, std::memory_order_acq_rel) == 1)
                {
                  doneSignal_.release();
                }
              }
            });
      }
    }
    catch (...)
    {
      stopWorkers();
      numThreads_ = 1;
    }
  }

  ~ScopedParallelTeam() { stopWorkers(); }

  ScopedParallelTeam(const ScopedParallelTeam &) = delete;
  ScopedParallelTeam &operator=(const ScopedParallelTeam &) = delete;

  [[nodiscard]] std::size_t size() const noexcept { return numThreads_; }

  template <typename Fn>
  void run(Fn &&fn)
  {
    if (numThreads_ <= 1)
    {
      fn(std::size_t{0}, std::size_t{1});
      return;
    }
    std::function<void(std::size_t, std::size_t)> wrapped(std::forward<Fn>(fn));
    currentTask_ = &wrapped;
    firstError_ = nullptr;
    pendingWorkers_.store(workers_.size(), std::memory_order_release);
    for (std::size_t wIdx = 0; wIdx < workers_.size(); ++wIdx)
    {
      startSignals_[wIdx].sem.release();
    }

    std::exception_ptr mainError{};
    try
    {
      wrapped(std::size_t{0}, numThreads_);
    }
    catch (...)
    {
      mainError = std::current_exception();
    }

    doneSignal_.acquire();
    currentTask_ = nullptr;
    if (mainError) std::rethrow_exception(mainError);
    if (firstError_) std::rethrow_exception(firstError_);
  }

 private:
  struct SemaphoreSlot
  {
    std::binary_semaphore sem{0};
  };

  void stopWorkers() noexcept
  {
    if (workers_.empty()) return;
    stop_.store(true, std::memory_order_release);
    for (std::size_t wIdx = 0; wIdx < workers_.size(); ++wIdx)
    {
      startSignals_[wIdx].sem.release();
    }
    for (auto &worker : workers_)
    {
      if (worker.joinable()) worker.join();
    }
    workers_.clear();
  }

  std::size_t numThreads_{1};
  std::deque<SemaphoreSlot> startSignals_{};
  std::binary_semaphore doneSignal_{0};
  std::atomic<bool> stop_{false};
  std::atomic<std::size_t> pendingWorkers_{0};
  const std::function<void(std::size_t, std::size_t)> *currentTask_{nullptr};
  std::mutex errorMutex_{};
  std::exception_ptr firstError_{};
  std::vector<std::jthread> workers_{};
};

void applyLeakyReluInPlace(float *data, std::size_t count)
{
  for (std::size_t i = 0; i < count; ++i)
  {
    const float v = data[i];
    data[i] = v < 0.0f ? v * kLeakyReluSlope : v;
  }
}

// Row-major C[M, N] = A[M, K] * B[K, N] + beta * C[M, N] mapped without transposes to Fortran column-major sgemm_:
// C^T (N x M) = B^T (N x K) * A^T (K x M) + beta * C^T (N x M).
void gemmRowMajor(const float *a, std::size_t mRows, std::size_t kInner, const float *b, std::size_t nCols, float beta,
                  float *c)
{
  if (mRows == 0 || nCols == 0 || kInner == 0) return;

  constexpr std::size_t kMaxBlasChunk = std::size_t{1} << 20;
  const BlasInt nF = static_cast<BlasInt>(nCols);
  const BlasInt kF = static_cast<BlasInt>(kInner);
  const float alpha = 1.0f;

  for (std::size_t m0 = 0; m0 < mRows; m0 += kMaxBlasChunk)
  {
    const std::size_t chunk = std::min(kMaxBlasChunk, mRows - m0);
    const BlasInt mF = static_cast<BlasInt>(chunk);
    sgemm_("N", "N", &nF, &mF, &kF, &alpha, b, &nF, a + m0 * kInner, &kF, &beta, c + m0 * nCols, &nF);
  }
}

void applyLinear(const float *input, std::size_t rows, const LinearLayer &layer, float *output, bool accumulate,
                 bool applyLeakyRelu, ScopedParallelTeam *team = nullptr)
{
  if (rows == 0) return;
  const std::size_t outDim = layer.outFeatures;
  const float *bias = layer.bias.data();

  if (!accumulate)
  {
    if (team != nullptr && team->size() > 1 && rows * outDim >= 65536)
    {
      team->run(
          [&](std::size_t tid, std::size_t nt)
          {
            const std::size_t r0 = (rows * tid) / nt;
            const std::size_t r1 = (rows * (tid + 1)) / nt;
            for (std::size_t r = r0; r < r1; ++r)
            {
              std::copy_n(bias, outDim, output + r * outDim);
            }
          });
    }
    else
    {
      for (std::size_t r = 0; r < rows; ++r)
      {
        std::copy_n(bias, outDim, output + r * outDim);
      }
    }
  }

  // Single main-thread BLAS sgemm_ dispatch avoids nested OpenMP/GCD oversubscription in OpenBLAS, MKL, and Accelerate.
  gemmRowMajor(input, rows, layer.inFeatures, layer.weightT.data(), outDim, 1.0f, output);

  if (applyLeakyRelu)
  {
    const std::size_t total = rows * outDim;
    if (team != nullptr && team->size() > 1 && total >= 65536)
    {
      team->run(
          [&](std::size_t tid, std::size_t nt)
          {
            const std::size_t i0 = (total * tid) / nt;
            const std::size_t i1 = (total * (tid + 1)) / nt;
            applyLeakyReluInPlace(output + i0, i1 - i0);
          });
    }
    else
    {
      applyLeakyReluInPlace(output, total);
    }
  }
}

// Batched im2col + BLAS sgemm_ for Conv1d(inCh -> outCh, kernelSize=K, stride=1, padding=pad)
// on input [N, inCh, lengthIn] -> output [N, outCh, lengthOut].
void applyConv1dBatched(const std::vector<float> &input, std::size_t numAtoms, std::size_t inCh, std::size_t lengthIn,
                        std::size_t kernelSize, std::size_t pad, const LinearLayer &convLinear, bool applyLeakyRelu,
                        std::vector<float> &output, std::vector<float> &im2colScratch,
                        std::vector<float> &gemmOutScratch, ScopedParallelTeam &team)
{
  const std::size_t paddedLen = lengthIn + 2 * pad;
  const std::size_t lengthOut = paddedLen - kernelSize + 1;
  const std::size_t outCh = convLinear.outFeatures;
  const std::size_t patchDim = inCh * kernelSize;
  output.resize(numAtoms * outCh * lengthOut);

  // Fast zero-copy path when lengthOut == 1 and pad == 0 (e.g., final readout conv10: [N, 256, 4] -> [N, 1, 1]),
  // where [N, inCh, kernelSize] is already laid out identically to [N, inCh * kernelSize].
  if (lengthOut == 1 && pad == 0 && kernelSize == lengthIn)
  {
    applyLinear(input.data(), numAtoms, convLinear, output.data(), false, applyLeakyRelu, &team);
    return;
  }

  const std::size_t maxBatchAtoms = std::min(numAtoms, std::max(kConvAtomChunkSize, team.size() * 64));
  im2colScratch.resize(maxBatchAtoms * lengthOut * patchDim);
  gemmOutScratch.resize(maxBatchAtoms * lengthOut * outCh);
  const float *bias = convLinear.bias.data();

  for (std::size_t atomStart = 0; atomStart < numAtoms; atomStart += maxBatchAtoms)
  {
    const std::size_t batchAtoms = std::min(maxBatchAtoms, numAtoms - atomStart);
    const std::size_t totalRows = batchAtoms * lengthOut;

    const auto packSlice = [&](std::size_t bBegin, std::size_t bEnd)
    {
      for (std::size_t b = bBegin; b < bEnd; ++b)
      {
        const float *inSample = input.data() + (atomStart + b) * inCh * lengthIn;
        for (std::size_t t = 0; t < lengthOut; ++t)
        {
          float *patch = im2colScratch.data() + (b * lengthOut + t) * patchDim;
          for (std::size_t c = 0; c < inCh; ++c)
          {
            const float *inChannel = inSample + c * lengthIn;
            float *patchRow = patch + c * kernelSize;
            for (std::size_t k = 0; k < kernelSize; ++k)
            {
              const std::size_t pos = t + k;
              patchRow[k] = (pos < pad || pos >= pad + lengthIn) ? 0.0f : inChannel[pos - pad];
            }
          }
          std::copy_n(bias, outCh, gemmOutScratch.data() + (b * lengthOut + t) * outCh);
        }
      }
    };

    if (team.size() > 1 && batchAtoms >= 64)
    {
      team.run([&](std::size_t tid, std::size_t nt)
               { packSlice((batchAtoms * tid) / nt, (batchAtoms * (tid + 1)) / nt); });
    }
    else
    {
      packSlice(0, batchAtoms);
    }

    gemmRowMajor(im2colScratch.data(), totalRows, patchDim, convLinear.weightT.data(), outCh, 1.0f,
                 gemmOutScratch.data());

    const auto unpackSlice = [&](std::size_t bBegin, std::size_t bEnd)
    {
      for (std::size_t b = bBegin; b < bEnd; ++b)
      {
        const float *srcAtom = gemmOutScratch.data() + b * lengthOut * outCh;
        float *dstAtom = output.data() + (atomStart + b) * outCh * lengthOut;
        for (std::size_t t = 0; t < lengthOut; ++t)
        {
          const float *srcRow = srcAtom + t * outCh;
          for (std::size_t o = 0; o < outCh; ++o)
          {
            float v = srcRow[o];
            if (applyLeakyRelu && v < 0.0f) v *= kLeakyReluSlope;
            dstAtom[o * lengthOut + t] = v;
          }
        }
      }
    };

    if (team.size() > 1 && batchAtoms >= 64)
    {
      team.run([&](std::size_t tid, std::size_t nt)
               { unpackSlice((batchAtoms * tid) / nt, (batchAtoms * (tid + 1)) / nt); });
    }
    else
    {
      unpackSlice(0, batchAtoms);
    }
  }
}

double3 wrapFractionalClean(const double3 &raw)
{
  double3 s = double3::fract(raw);
  if (s.x < 1.0e-12 || 1.0 - s.x < 1.0e-12) s.x = 0.0;
  if (s.y < 1.0e-12 || 1.0 - s.y < 1.0e-12) s.y = 0.0;
  if (s.z < 1.0e-12 || 1.0 - s.z < 1.0e-12) s.z = 0.0;
  return s;
}

/// The perpendicular widths of a box the model can be evaluated in: finite and at least 0.001 A, which a degenerate
/// cell (a length of zero, an angle that closes the cell) is not. Throws for any other box.
double3 perpendicularWidthsOfUsableBox(const SimulationBox &simulationBox)
{
  const double3 widths = simulationBox.perpendicularWidths();
  if (!isFiniteValue(widths.x) || !isFiniteValue(widths.y) || !isFiniteValue(widths.z) || !(widths.x >= 1.0e-3) ||
      !(widths.y >= 1.0e-3) || !(widths.z >= 1.0e-3))
  {
    throw std::runtime_error(
        "[PACMAN]: simulation box perpendicular widths must be finite and at least 0.001 A (non-degenerate cell)\n");
  }
  return widths;
}

std::uint64_t canonicalDoubleBits(double value) noexcept
{
  return value == 0.0 ? std::uint64_t{0} : std::bit_cast<std::uint64_t>(value);
}

std::uint64_t mixHash64(std::uint64_t seed, std::uint64_t value) noexcept
{
  value += 0x9E3779B97F4A7C15ull;
  value = (value ^ (value >> 30u)) * 0xBF58476D1CE4E5B9ull;
  value = (value ^ (value >> 27u)) * 0x94D049BB133111EBull;
  value ^= (value >> 31u);
  return seed ^ (value + 0x9E3779B97F4A7C15ull + (seed << 6u) + (seed >> 2u));
}

struct CachedStructureCharges
{
  PACMANCharge::Model model{};
  std::array<std::uint64_t, 9> cellBits{};
  std::vector<std::uint8_t> atomicNumbers{};
  std::vector<std::array<std::uint64_t, 3>> fracBits{};
  std::uint64_t hash{};
  std::vector<double> charges{};
};

std::mutex &structureCacheMutex()
{
  static std::mutex m;
  return m;
}

std::deque<CachedStructureCharges> &structureCacheDeque()
{
  static std::deque<CachedStructureCharges> cache;
  return cache;
}

void averageAndReplaceByRoundedKey(std::vector<double> &values, int decimals)
{
  if (values.empty()) return;

  const double scale = (decimals == 3) ? 1000.0 : 100.0;
  constexpr std::int64_t kDirectHalfRange = 16384;
  constexpr std::size_t kDirectTableSize = static_cast<std::size_t>(2 * kDirectHalfRange + 1);

  std::vector<std::int64_t> keys(values.size());
  bool allInDirectRange = true;
  for (std::size_t i = 0; i < values.size(); ++i)
  {
    // std::rint rounds ties-to-even and maps both -0.0004 and +0.0004 to integer 0 (matching Python -0.0 == 0.0).
    const std::int64_t key = static_cast<std::int64_t>(std::rint(values[i] * scale));
    keys[i] = key;
    if (key < -kDirectHalfRange || key > kDirectHalfRange)
    {
      allInDirectRange = false;
    }
  }

  if (allInDirectRange)
  {
    struct Bucket
    {
      double sum{0.0};
      std::size_t count{0};
    };
    std::vector<Bucket> table(kDirectTableSize);
    for (std::size_t i = 0; i < values.size(); ++i)
    {
      const std::size_t idx = static_cast<std::size_t>(keys[i] + kDirectHalfRange);
      table[idx].sum += values[i];
      ++table[idx].count;
    }
    for (std::size_t i = 0; i < values.size(); ++i)
    {
      const Bucket &b = table[static_cast<std::size_t>(keys[i] + kDirectHalfRange)];
      values[i] = b.sum / static_cast<double>(b.count);
    }
    return;
  }

  std::unordered_map<std::int64_t, std::pair<double, std::size_t>> groups;
  groups.reserve(values.size());
  for (std::size_t i = 0; i < values.size(); ++i)
  {
    auto &[sum, count] = groups[keys[i]];
    sum += values[i];
    ++count;
  }
  for (std::size_t i = 0; i < values.size(); ++i)
  {
    const auto &[sum, count] = groups[keys[i]];
    values[i] = sum / static_cast<double>(count);
  }
}

// Evaluates Gaussian distance basis exp(-(5*d - k)^2) around peak k0 = clamp(round(5*d), 0, 30) using outward
// 2-exp recurrence over |k - k0| <= 5 (terms with |k - k0| >= 6 are <= exp(-30.25) = 7.3e-14 << fp32 ULP)
// and projects directly through edgeEmbedding (31 -> 128) without materializing the E x 31 basis matrix.
void computeEdgeEmbeddingRow(double distance, const LinearLayer &edgeEmbedding, float *outRow)
{
  // Precomputed exp(-m^2) for m = 1..5.
  static constexpr std::array<double, 6> kExpNegM2{
      1.0,
      0.3678794411714423215955,
      0.0183156388887341802937,
      1.234098040866795494976e-4,
      1.125351747192591145143e-7,
      1.388794386496402089635e-11,
  };

  const double s = 5.0 * distance;
  const int k0 = std::clamp(static_cast<int>(std::rint(s)), 0, static_cast<int>(kEdgeFeatureInputDim) - 1);
  const double u = s - static_cast<double>(k0);

  const double g0 = std::exp(-u * u);
  const double expPos2u = std::exp(2.0 * u);
  const double expNeg2u = 1.0 / expPos2u;

  std::array<float, 11> weights{};
  std::array<std::size_t, 11> indices{};

  double powNeg = 1.0;
  std::array<float, 5> leftVals{};
  for (std::size_t m = 1; m <= 5; ++m)
  {
    powNeg *= expNeg2u;
    leftVals[m - 1] = static_cast<float>(g0 * kExpNegM2[m] * powNeg);
  }

  std::size_t count = 0;
  for (int m = 5; m >= 1; --m)
  {
    const int k = k0 - m;
    if (k >= 0)
    {
      indices[count] = static_cast<std::size_t>(k);
      weights[count] = leftVals[static_cast<std::size_t>(m - 1)];
      ++count;
    }
  }

  indices[count] = static_cast<std::size_t>(k0);
  weights[count] = static_cast<float>(g0);
  ++count;

  double powPos = 1.0;
  for (int m = 1; m <= 5; ++m)
  {
    powPos *= expPos2u;
    const int k = k0 + m;
    if (k < static_cast<int>(kEdgeFeatureInputDim))
    {
      indices[count] = static_cast<std::size_t>(k);
      weights[count] = static_cast<float>(g0 * kExpNegM2[static_cast<std::size_t>(m)] * powPos);
      ++count;
    }
  }

  std::copy_n(edgeEmbedding.bias.data(), kHiddenDim, outRow);
  const float *wT = edgeEmbedding.weightT.data();
  for (std::size_t idx = 0; idx < count; ++idx)
  {
    const float g = weights[idx];
    const float *wRow = wT + indices[idx] * kHiddenDim;
    for (std::size_t o = 0; o < kHiddenDim; ++o)
    {
      outRow[o] += g * wRow[o];
    }
  }
}
}  // namespace

std::optional<PACMANCharge::Model> PACMANCharge::modelFromString(std::string_view value)
{
  const std::string text(value);
  if (caseInSensStringCompare(text, "DDEC6") || caseInSensStringCompare(text, "DDEC"))
  {
    return Model::DDEC6;
  }
  if (caseInSensStringCompare(text, "Bader"))
  {
    return Model::Bader;
  }
  if (caseInSensStringCompare(text, "CM5"))
  {
    return Model::CM5;
  }
  if (caseInSensStringCompare(text, "REPEAT"))
  {
    return Model::REPEAT;
  }
  return std::nullopt;
}

std::string_view PACMANCharge::modelName(Model model)
{
  switch (model)
  {
    case Model::DDEC6:
      return "DDEC6";
    case Model::Bader:
      return "Bader";
    case Model::CM5:
      return "CM5";
    case Model::REPEAT:
      return "REPEAT";
  }
  return "DDEC6";
}

void PACMANCharge::computePACMANChargesFractional(const ForceField &forceField, const SimulationBox &simulationBox,
                                                  std::span<Atom> fractionalFrameworkAtoms, Model model)
{
  const std::size_t numAtoms = fractionalFrameworkAtoms.size();
  if (numAtoms == 0) return;

  const double3 widths = perpendicularWidthsOfUsableBox(simulationBox);

  std::vector<std::uint8_t> atomicNumbers(numAtoms);
  std::vector<double3> fracCoords(numAtoms);
  std::vector<double3> cartCoords(numAtoms);
  std::vector<std::array<std::uint64_t, 3>> fracBits(numAtoms);

  const std::array<std::uint64_t, 9> cellBits{
      canonicalDoubleBits(simulationBox.cell.ax), canonicalDoubleBits(simulationBox.cell.ay),
      canonicalDoubleBits(simulationBox.cell.az), canonicalDoubleBits(simulationBox.cell.bx),
      canonicalDoubleBits(simulationBox.cell.by), canonicalDoubleBits(simulationBox.cell.bz),
      canonicalDoubleBits(simulationBox.cell.cx), canonicalDoubleBits(simulationBox.cell.cy),
      canonicalDoubleBits(simulationBox.cell.cz),
  };

  std::uint64_t structureHash = mixHash64(static_cast<std::uint64_t>(model), numAtoms);
  for (std::uint64_t cb : cellBits)
  {
    structureHash = mixHash64(structureHash, cb);
  }

  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    const std::size_t type = static_cast<std::size_t>(fractionalFrameworkAtoms[i].type);
    if (type >= forceField.pseudoAtoms.size())
    {
      throw std::runtime_error(std::format("[PACMAN]: atom type {} has no pseudo-atom (there are {})\n", type,
                                           forceField.pseudoAtoms.size()));
    }
    const std::size_t atomicNumber = forceField.pseudoAtoms[type].atomicNumber;
    if (atomicNumber == 0 || atomicNumber > 100)
    {
      throw std::runtime_error(
          std::format("[PACMAN]: pseudo-atom '{}' has atomic number {}, outside PACMAN's supported range 1..100\n",
                      forceField.pseudoAtoms[type].name, atomicNumber));
    }
    const double3 rawPos = fractionalFrameworkAtoms[i].position;
    if (!isFiniteValue(rawPos.x) || !isFiniteValue(rawPos.y) || !isFiniteValue(rawPos.z))
    {
      throw std::runtime_error(std::format("[PACMAN]: atom {} has a non-finite position\n", i));
    }
    atomicNumbers[i] = static_cast<std::uint8_t>(atomicNumber);
    fracCoords[i] = wrapFractionalClean(rawPos);
    cartCoords[i] = simulationBox.cell * fracCoords[i];

    fracBits[i] = {canonicalDoubleBits(fracCoords[i].x), canonicalDoubleBits(fracCoords[i].y),
                   canonicalDoubleBits(fracCoords[i].z)};
    structureHash = mixHash64(structureHash, atomicNumber);
    structureHash = mixHash64(structureHash, fracBits[i][0]);
    structureHash = mixHash64(structureHash, fracBits[i][1]);
    structureHash = mixHash64(structureHash, fracBits[i][2]);
  }

  // Multi-system / replica cache lookup (exact bitwise comparison on cell matrix, atomic numbers, and coordinates).
  if (numAtoms <= kMaxCachedStructureAtoms)
  {
    std::scoped_lock lock(structureCacheMutex());
    auto &cache = structureCacheDeque();
    for (auto it = cache.begin(); it != cache.end(); ++it)
    {
      if (it->hash == structureHash && it->model == model && it->cellBits == cellBits &&
          it->atomicNumbers == atomicNumbers && it->fracBits == fracBits)
      {
        const std::vector<double> cached = it->charges;
        if (std::next(it) != cache.end())
        {
          CachedStructureCharges promoted = std::move(*it);
          cache.erase(it);
          cache.push_back(std::move(promoted));
        }
        for (std::size_t i = 0; i < numAtoms; ++i)
        {
          fractionalFrameworkAtoms[i].charge = cached[i];
        }
        return;
      }
    }
  }

  const SemiFullGNWeights &w = cachedWeights(model);

  const std::size_t availCores = AvailableCores::count();
  const std::size_t desiredThreads = (numAtoms >= 96 && availCores > 1) ? std::min(availCores, numAtoms / 48) : 1;
  ScopedParallelTeam team(desiredThreads);

  // Fractional 3D cell list (~3.0 A target perpendicular subcell thickness, up to 128^3 subcells) with exact
  // triclinic Cauchy-Schwarz stencil bounds K_d = 1 + floor(M_d * (r_cut + 1e-6) / width_d).
  const auto chooseGridDim = [](double width) -> int
  {
    const double raw = std::floor(width / 3.0);
    if (!(raw >= 1.0)) return 1;
    if (raw > 128.0) return 128;
    return static_cast<int>(raw);
  };
  const int mx = chooseGridDim(widths.x);
  const int my = chooseGridDim(widths.y);
  const int mz = chooseGridDim(widths.z);
  const std::size_t numCells =
      static_cast<std::size_t>(mx) * static_cast<std::size_t>(my) * static_cast<std::size_t>(mz);

  const auto fracToCell = [](double f, int m) -> int
  {
    int c = static_cast<int>(f * static_cast<double>(m));
    if (c < 0) c = 0;
    if (c >= m) c = m - 1;
    return c;
  };

  std::vector<int> atomCellX(numAtoms);
  std::vector<int> atomCellY(numAtoms);
  std::vector<int> atomCellZ(numAtoms);
  std::vector<std::size_t> cellHead(numCells + 1, 0);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    const int cx = fracToCell(fracCoords[i].x, mx);
    const int cy = fracToCell(fracCoords[i].y, my);
    const int cz = fracToCell(fracCoords[i].z, mz);
    atomCellX[i] = cx;
    atomCellY[i] = cy;
    atomCellZ[i] = cz;
    const std::size_t cellIdx =
        (static_cast<std::size_t>(cx) * static_cast<std::size_t>(my) + static_cast<std::size_t>(cy)) *
            static_cast<std::size_t>(mz) +
        static_cast<std::size_t>(cz);
    ++cellHead[cellIdx + 1];
  }
  for (std::size_t c = 0; c < numCells; ++c)
  {
    cellHead[c + 1] += cellHead[c];
  }
  std::vector<std::size_t> cellWritePos = cellHead;
  std::vector<std::size_t> cellAtoms(numAtoms);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    const std::size_t cellIdx = (static_cast<std::size_t>(atomCellX[i]) * static_cast<std::size_t>(my) +
                                 static_cast<std::size_t>(atomCellY[i])) *
                                    static_cast<std::size_t>(mz) +
                                static_cast<std::size_t>(atomCellZ[i]);
    cellAtoms[cellWritePos[cellIdx]++] = i;
  }

  struct StencilStep
  {
    std::size_t wrappedCell{};
    double latticeShift{};
    bool zeroShift{};
  };
  const auto buildStencilTable = [](int m, double width, int &outLen) -> std::vector<StencilStep>
  {
    const int halfSpan = 1 + static_cast<int>(std::floor((static_cast<double>(m) * (kCutoffRadius + 1.0e-6)) / width));
    outLen = 2 * halfSpan + 1;
    std::vector<StencilStep> table(static_cast<std::size_t>(m * outLen));
    for (int c = 0; c < m; ++c)
    {
      for (int d = -halfSpan; d <= halfSpan; ++d)
      {
        const int g = c + d;
        int q = g / m;
        int r = g % m;
        if (r < 0)
        {
          r += m;
          --q;
        }
        table[static_cast<std::size_t>(c * outLen + (d + halfSpan))] = {static_cast<std::size_t>(r),
                                                                        static_cast<double>(q), (q == 0)};
      }
    }
    return table;
  };

  int sxLen = 0;
  int syLen = 0;
  int szLen = 0;
  const std::vector<StencilStep> stepsX = buildStencilTable(mx, widths.x, sxLen);
  const std::vector<StencilStep> stepsY = buildStencilTable(my, widths.y, syLen);
  const std::vector<StencilStep> stepsZ = buildStencilTable(mz, widths.z, szLen);

  struct NeighborCandidate
  {
    double d2{};
    std::size_t neighborIndex{};
  };

  struct ThreadEdgeChunk
  {
    std::vector<std::uint32_t> dst{};
    std::vector<double> dist{};
  };

  const std::size_t nt = team.size();
  std::vector<ThreadEdgeChunk> threadChunks(nt);
  std::vector<std::size_t> degree(numAtoms, 0);
  std::vector<float> invDegree(numAtoms, 0.0f);
  std::atomic<bool> abortSearch{false};

  const double cutoffSq = kCutoffRadius * kCutoffRadius;
  const double coincidenceSq = 1.0e-3 * 1.0e-3;
  const double3 colA = simulationBox.cell.v[0];
  const double3 colB = simulationBox.cell.v[1];
  const double3 colC = simulationBox.cell.v[2];

  // Lock-free atom-partitioned neighbor search + squared-distance partial sort.
  team.run(
      [&](std::size_t tid, std::size_t numWorkers)
      {
        const std::size_t iBegin = (numAtoms * tid) / numWorkers;
        const std::size_t iEnd = (numAtoms * (tid + 1)) / numWorkers;
        if (iBegin >= iEnd) return;

        ThreadEdgeChunk &chunk = threadChunks[tid];
        chunk.dst.reserve((iEnd - iBegin) * 40);
        chunk.dist.reserve((iEnd - iBegin) * 40);
        std::vector<NeighborCandidate> candidates;
        candidates.reserve(128);

        const auto cmpCand = [](const NeighborCandidate &a, const NeighborCandidate &b) noexcept
        {
          if (a.d2 != b.d2) return a.d2 < b.d2;
          return a.neighborIndex < b.neighborIndex;
        };

        for (std::size_t i = iBegin; i < iEnd; ++i)
        {
          if (abortSearch.load(std::memory_order_relaxed)) return;
          candidates.clear();

          const double3 ri = cartCoords[i];
          const StencilStep *rowX = stepsX.data() + static_cast<std::size_t>(atomCellX[i] * sxLen);
          const StencilStep *rowY = stepsY.data() + static_cast<std::size_t>(atomCellY[i] * syLen);
          const StencilStep *rowZ = stepsZ.data() + static_cast<std::size_t>(atomCellZ[i] * szLen);

          for (int ix = 0; ix < sxLen; ++ix)
          {
            const StencilStep &stX = rowX[ix];
            const double3 shiftXMinusRi = colA * stX.latticeShift - ri;
            const std::size_t baseX = stX.wrappedCell * static_cast<std::size_t>(my);

            for (int iy = 0; iy < syLen; ++iy)
            {
              const StencilStep &stY = rowY[iy];
              const double3 shiftXYMinusRi = shiftXMinusRi + colB * stY.latticeShift;
              const std::size_t baseXY = (baseX + stY.wrappedCell) * static_cast<std::size_t>(mz);
              const bool zeroXY = stX.zeroShift && stY.zeroShift;

              for (int iz = 0; iz < szLen; ++iz)
              {
                const StencilStep &stZ = rowZ[iz];
                const std::size_t cellIdx = baseXY + stZ.wrappedCell;
                const std::size_t cBegin = cellHead[cellIdx];
                const std::size_t cEnd = cellHead[cellIdx + 1];
                if (cBegin == cEnd) continue;

                const double3 shiftMinusRi = shiftXYMinusRi + colC * stZ.latticeShift;
                const bool isOriginImage = zeroXY && stZ.zeroShift;

                for (std::size_t p = cBegin; p < cEnd; ++p)
                {
                  const std::size_t j = cellAtoms[p];
                  if (isOriginImage && j == i) continue;
                  const double3 dr = cartCoords[j] + shiftMinusRi;
                  const double d2 = double3::dot(dr, dr);
                  if (d2 <= cutoffSq)
                  {
                    if (d2 < coincidenceSq)
                    {
                      abortSearch.store(true, std::memory_order_relaxed);
                      throw std::runtime_error(std::format(
                          "[PACMAN]: atoms {} ('{}') and {} ('{}') are less than 0.001 A apart; coincident atoms are "
                          "not supported\n",
                          i, forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[i].type)].name, j,
                          forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[j].type)].name));
                    }
                    candidates.push_back({d2, j});
                  }
                }
              }
            }
          }

          const std::size_t kept = std::min(candidates.size(), kMaxNeighbors);
          if (candidates.size() > kMaxNeighbors)
          {
            std::partial_sort(candidates.begin(), candidates.begin() + static_cast<std::ptrdiff_t>(kMaxNeighbors),
                              candidates.end(), cmpCand);
          }
          else
          {
            std::sort(candidates.begin(), candidates.end(), cmpCand);
          }

          degree[i] = kept;
          if (kept > 0)
          {
            invDegree[i] = 1.0f / static_cast<float>(kept);
          }

          const std::size_t oldEdgeCount = chunk.dst.size();
          chunk.dst.resize(oldEdgeCount + kept);
          chunk.dist.resize(oldEdgeCount + kept);
          for (std::size_t k = 0; k < kept; ++k)
          {
            chunk.dst[oldEdgeCount + k] = static_cast<std::uint32_t>(candidates[k].neighborIndex);
            chunk.dist[oldEdgeCount + k] = std::sqrt(candidates[k].d2);
          }
        }
      });

  // Release cell-list index buffers before allocating full edge feature matrix on million-atom supercells.
  atomCellX = {};
  atomCellY = {};
  atomCellZ = {};
  cellHead = {};
  cellWritePos = {};
  cellAtoms = {};
  cartCoords = {};

  std::vector<std::size_t> edgeRowPtr(numAtoms + 1, 0);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    edgeRowPtr[i + 1] = edgeRowPtr[i] + degree[i];
  }
  degree = {};
  const std::size_t numEdges = edgeRowPtr[numAtoms];

  std::vector<std::uint32_t> edgeDst(numEdges);
  std::vector<float> nbrFea(numEdges * kHiddenDim);
  if (numEdges > 0)
  {
    team.run(
        [&](std::size_t tid, std::size_t numWorkers)
        {
          const std::size_t iBegin = (numAtoms * tid) / numWorkers;
          const std::size_t iEnd = (numAtoms * (tid + 1)) / numWorkers;
          if (iBegin >= iEnd) return;
          const std::size_t eOffset = edgeRowPtr[iBegin];
          const std::size_t eCount = edgeRowPtr[iEnd] - eOffset;
          if (eCount == 0) return;
          ThreadEdgeChunk &chunk = threadChunks[tid];
          std::copy_n(chunk.dst.data(), eCount, edgeDst.data() + eOffset);
          for (std::size_t k = 0; k < eCount; ++k)
          {
            computeEdgeEmbeddingRow(chunk.dist[k], w.edgeEmbedding, nbrFea.data() + (eOffset + k) * kHiddenDim);
          }
          chunk.dst = {};
          chunk.dist = {};
        });
  }
  threadChunks = {};

  // Direct sparse nodeEmbedding (104 -> 128): 1 non-zero one-hot element row + 3 fractional coordinates.
  std::vector<float> atomFea(numAtoms * kHiddenDim);
  {
    const float *nodeWT = w.nodeEmbedding.weightT.data();
    const float *nodeBias = w.nodeEmbedding.bias.data();
    const float *wFx = nodeWT + 101 * kHiddenDim;
    const float *wFy = nodeWT + 102 * kHiddenDim;
    const float *wFz = nodeWT + 103 * kHiddenDim;
    for (std::size_t i = 0; i < numAtoms; ++i)
    {
      float *outRow = atomFea.data() + i * kHiddenDim;
      const float *wElem = nodeWT + static_cast<std::size_t>(atomicNumbers[i]) * kHiddenDim;
      const float fx = static_cast<float>(fracCoords[i].x);
      const float fy = static_cast<float>(fracCoords[i].y);
      const float fz = static_cast<float>(fracCoords[i].z);
      for (std::size_t c = 0; c < kHiddenDim; ++c)
      {
        outRow[c] = nodeBias[c] + wElem[c] + fx * wFx[c] + fy * wFy[c] + fz * wFz[c];
      }
    }
  }

  // Partition atoms into contiguous CSR edge chunks (~65k edges / ~32 MB per buffer) so ekBufA and ekBufB stay
  // inside L3 cache and require < 70 MB of scratch RAM even on 1,000,000+ atom supercells (~35M+ edges).
  std::vector<std::size_t> chunkAtomBounds;
  chunkAtomBounds.push_back(0);
  std::size_t maxChunkEdges = 0;
  if (numEdges > 0)
  {
    std::size_t chunkStartAtom = 0;
    for (std::size_t i = 0; i < numAtoms; ++i)
    {
      const std::size_t spanEdges = edgeRowPtr[i + 1] - edgeRowPtr[chunkStartAtom];
      if (spanEdges >= kEdgeMlpChunkTarget || i + 1 == numAtoms)
      {
        chunkAtomBounds.push_back(i + 1);
        maxChunkEdges = std::max(maxChunkEdges, spanEdges);
        chunkStartAtom = i + 1;
      }
    }
  }

  std::vector<float> nodeProj(numAtoms * 2 * kHiddenDim);
  std::vector<float> ekBufA(maxChunkEdges * kHiddenDim);
  std::vector<float> ekBufB(maxChunkEdges * kHiddenDim);
  std::vector<float> rhoEV(numAtoms * kHiddenDim);
  std::vector<float> viBufA(numAtoms * kHiddenDim);
  std::vector<float> viBufB(numAtoms * kHiddenDim);

  for (std::size_t l = 0; l < kNumGraphConvLayers; ++l)
  {
    const GraphConvWeights &conv = w.convs[l];

    if (numEdges > 0)
    {
      // Algebraic decomposition of phiE0 (384 -> 128):
      // 1) Project all unit-cell atoms once: nodeProj[i] = [W_src * a_i + b_phiE0 | W_dst * a_i] (N x 256).
      applyLinear(atomFea.data(), numAtoms, conv.phiE0Node, nodeProj.data(), false, false, &team);

      // 2) Stream CSR edge chunks through L3-resident ekBufA / ekBufB buffers.
      for (std::size_t cIdx = 0; cIdx + 1 < chunkAtomBounds.size(); ++cIdx)
      {
        const std::size_t aBegin = chunkAtomBounds[cIdx];
        const std::size_t aEnd = chunkAtomBounds[cIdx + 1];
        const std::size_t aCount = aEnd - aBegin;
        const std::size_t eOffset = edgeRowPtr[aBegin];
        const std::size_t eCount = edgeRowPtr[aEnd] - eOffset;

        if (eCount == 0)
        {
          std::fill_n(rhoEV.data() + aBegin * kHiddenDim, aCount * kHiddenDim, 0.0f);
          continue;
        }

        const bool parallelChunk = (team.size() > 1 && eCount >= 8192);

        const auto gatherNodePairs = [&](std::size_t iBegin, std::size_t iEnd)
        {
          for (std::size_t i = iBegin; i < iEnd; ++i)
          {
            const float *srcVec = nodeProj.data() + i * (2 * kHiddenDim);
            const std::size_t eBegin = edgeRowPtr[i];
            const std::size_t eEnd = edgeRowPtr[i + 1];
            for (std::size_t e = eBegin; e < eEnd; ++e)
            {
              const float *dstVec =
                  nodeProj.data() + static_cast<std::size_t>(edgeDst[e]) * (2 * kHiddenDim) + kHiddenDim;
              float *outVec = ekBufA.data() + (e - eOffset) * kHiddenDim;
              for (std::size_t c = 0; c < kHiddenDim; ++c)
              {
                outVec[c] = srcVec[c] + dstVec[c];
              }
            }
          }
        };

        if (parallelChunk)
        {
          team.run(
              [&](std::size_t tid, std::size_t numWorkers)
              { gatherNodePairs(aBegin + (aCount * tid) / numWorkers, aBegin + (aCount * (tid + 1)) / numWorkers); });
        }
        else
        {
          gatherNodePairs(aBegin, aEnd);
        }

        applyLinear(nbrFea.data() + eOffset * kHiddenDim, eCount, conv.phiE0Edge, ekBufA.data(), true, true, &team);
        applyLinear(ekBufA.data(), eCount, conv.phiE2, ekBufB.data(), false, true, &team);
        applyLinear(ekBufB.data(), eCount, conv.phiE4, ekBufA.data(), false, false, &team);

        const auto poolAndUpdateEdges = [&](std::size_t iBegin, std::size_t iEnd)
        {
          for (std::size_t i = iBegin; i < iEnd; ++i)
          {
            float *rhoRow = rhoEV.data() + i * kHiddenDim;
            std::fill_n(rhoRow, kHiddenDim, 0.0f);
            const std::size_t eBegin = edgeRowPtr[i];
            const std::size_t eEnd = edgeRowPtr[i + 1];
            if (eBegin == eEnd) continue;

            for (std::size_t e = eBegin; e < eEnd; ++e)
            {
              const float *ekRow = ekBufA.data() + (e - eOffset) * kHiddenDim;
              float *nfRow = nbrFea.data() + e * kHiddenDim;
              for (std::size_t c = 0; c < kHiddenDim; ++c)
              {
                const float v = ekRow[c];
                rhoRow[c] += v;
                nfRow[c] += v;
              }
            }
            const float scale = invDegree[i];
            for (std::size_t c = 0; c < kHiddenDim; ++c)
            {
              rhoRow[c] *= scale;
            }
          }
        };

        if (parallelChunk)
        {
          team.run(
              [&](std::size_t tid, std::size_t numWorkers) {
                poolAndUpdateEdges(aBegin + (aCount * tid) / numWorkers, aBegin + (aCount * (tid + 1)) / numWorkers);
              });
        }
        else
        {
          poolAndUpdateEdges(aBegin, aEnd);
        }
      }
    }
    else
    {
      std::fill(rhoEV.begin(), rhoEV.end(), 0.0f);
    }

    // Decomposed phiV0 (256 -> 128) + phiV2 + bnV-folded phiV4 accumulated directly into atomFea.
    applyLinear(atomFea.data(), numAtoms, conv.phiV0Atom, viBufA.data(), false, false, &team);
    applyLinear(rhoEV.data(), numAtoms, conv.phiV0Rho, viBufA.data(), true, true, &team);
    applyLinear(viBufA.data(), numAtoms, conv.phiV2, viBufB.data(), false, true, &team);

    const float *v4Bias = conv.phiV4.bias.data();
    for (std::size_t i = 0; i < numAtoms; ++i)
    {
      float *afRow = atomFea.data() + i * kHiddenDim;
      for (std::size_t c = 0; c < kHiddenDim; ++c)
      {
        afRow[c] += v4Bias[c];
      }
    }
    applyLinear(viBufB.data(), numAtoms, conv.phiV4, atomFea.data(), true, false, &team);
  }

  // Final layer CSR edge pooling: rhoEV[i] = mean_{e in row i} nbrFea[e], then release huge edge tensors early.
  const auto finalPoolSlice = [&](std::size_t iBegin, std::size_t iEnd)
  {
    for (std::size_t i = iBegin; i < iEnd; ++i)
    {
      float *sumRow = rhoEV.data() + i * kHiddenDim;
      std::fill_n(sumRow, kHiddenDim, 0.0f);
      const std::size_t eBegin = edgeRowPtr[i];
      const std::size_t eEnd = edgeRowPtr[i + 1];
      if (eBegin == eEnd) continue;
      for (std::size_t e = eBegin; e < eEnd; ++e)
      {
        const float *nfRow = nbrFea.data() + e * kHiddenDim;
        for (std::size_t c = 0; c < kHiddenDim; ++c)
        {
          sumRow[c] += nfRow[c];
        }
      }
      const float scale = invDegree[i];
      for (std::size_t c = 0; c < kHiddenDim; ++c)
      {
        sumRow[c] *= scale;
      }
    }
  };
  if (team.size() > 1 && numEdges >= 8192)
  {
    team.run([&](std::size_t tid, std::size_t numWorkers)
             { finalPoolSlice((numAtoms * tid) / numWorkers, (numAtoms * (tid + 1)) / numWorkers); });
  }
  else
  {
    finalPoolSlice(0, numAtoms);
  }
  nbrFea = {};
  edgeDst = {};
  edgeRowPtr = {};
  ekBufA = {};
  ekBufB = {};
  nodeProj = {};

  // Decomposed atomNbrFeaEmbedding (256 -> 128) into viBufA
  applyLinear(atomFea.data(), numAtoms, w.nbrEmbAtom, viBufA.data(), false, false, &team);
  applyLinear(rhoEV.data(), numAtoms, w.nbrEmbRho, viBufA.data(), true, false, &team);

  // phi_pos: BatchNorm-folded Linear(128 -> 512) + LeakyReLU(0.2), viewed as [N, 64, 8]
  std::vector<float> convBufA(numAtoms * 512);
  std::vector<float> convBufB;
  std::vector<float> im2colScratch;
  std::vector<float> gemmOutScratch;
  applyLinear(viBufA.data(), numAtoms, w.phiPosLinear, convBufA.data(), false, true, &team);

  // Batched im2col + BLAS sgemm_ 1D convolution readout head:
  // [N,64,8] -> [N,512,6] -> [N,512,4] -> [N,256,4] -> [N,256,4] -> [N,1,1]
  applyConv1dBatched(convBufA, numAtoms, 64, 8, 3, 0, w.conv0, true, convBufB, im2colScratch, gemmOutScratch, team);
  applyConv1dBatched(convBufB, numAtoms, 512, 6, 3, 0, w.conv3, true, convBufA, im2colScratch, gemmOutScratch, team);
  applyConv1dBatched(convBufA, numAtoms, 512, 4, 3, 1, w.conv6, true, convBufB, im2colScratch, gemmOutScratch, team);
  applyConv1dBatched(convBufB, numAtoms, 256, 4, 3, 1, w.conv8, true, convBufA, im2colScratch, gemmOutScratch, team);
  applyConv1dBatched(convBufA, numAtoms, 256, 4, 4, 0, w.conv10, false, convBufB, im2colScratch, gemmOutScratch, team);

  std::vector<double> charges(numAtoms);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    charges[i] = static_cast<double>(convBufB[i]) * w.normalizerStd + w.normalizerMean;
  }

  // PACMAN post-processing (atom_type=true, neutral=true):
  // 1) Group similar raw charges at 3 decimal places and average within each group
  // 2) Neutralize by subtracting the mean and round to 6 decimal places (training dataset precision)
  // 3) Group at 2 decimal places and average within each group
  // 4) Neutralize in double precision so the unit cell is strictly charge-neutral while preserving group equality
  averageAndReplaceByRoundedKey(charges, 3);
  double mean0 = 0.0;
  for (double q : charges) mean0 += q;
  mean0 /= static_cast<double>(numAtoms);
  for (double &q : charges)
  {
    q = std::rint((q - mean0) * 1.0e6) * 1.0e-6;
  }

  averageAndReplaceByRoundedKey(charges, 2);
  double mean2 = 0.0;
  for (double q : charges) mean2 += q;
  mean2 /= static_cast<double>(numAtoms);
  for (double &q : charges)
  {
    q -= mean2;
  }
  double residual = 0.0;
  for (double q : charges) residual += q;
  residual /= static_cast<double>(numAtoms);
  for (double &q : charges)
  {
    q -= residual;
  }

  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    fractionalFrameworkAtoms[i].charge = charges[i];
  }

  if (numAtoms <= kMaxCachedStructureAtoms)
  {
    std::scoped_lock lock(structureCacheMutex());
    auto &cache = structureCacheDeque();
    const bool alreadyCached = std::ranges::any_of(cache,
                                                   [&](const CachedStructureCharges &entry)
                                                   {
                                                     return entry.hash == structureHash && entry.model == model &&
                                                            entry.cellBits == cellBits &&
                                                            entry.atomicNumbers == atomicNumbers &&
                                                            entry.fracBits == fracBits;
                                                   });
    if (!alreadyCached)
    {
      if (cache.size() >= kMaxStructureCacheEntries)
      {
        cache.pop_front();
      }
      cache.push_back(CachedStructureCharges{model, cellBits, std::move(atomicNumbers), std::move(fracBits),
                                             structureHash, std::move(charges)});
    }
  }
}

void PACMANCharge::computePACMANCharges(const ForceField &forceField, const SimulationBox &simulationBox,
                                        std::span<Atom> cartesianFrameworkAtoms, Model model)
{
  if (cartesianFrameworkAtoms.empty()) return;

  // The box is looked at before its inverse cell is used. The fractional positions below are the inverse cell
  // times the positions, floored and compared; the inverse of a degenerate cell is the cell divided by a
  // determinant of zero, and with -ffast-math nothing may be computed from, or compared with, a value that is not
  // a finite number. Such a box was refused only afterwards, by 'computePACMANChargesFractional', and an inverse
  // cell that is not finite next to a cell that is was not refused at all: the charges were computed for whatever
  // the wrapping made of the positions.
  static_cast<void>(perpendicularWidthsOfUsableBox(simulationBox));
  for (const double entry :
       {simulationBox.inverseCell.ax, simulationBox.inverseCell.ay, simulationBox.inverseCell.az,
        simulationBox.inverseCell.bx, simulationBox.inverseCell.by, simulationBox.inverseCell.bz,
        simulationBox.inverseCell.cx, simulationBox.inverseCell.cy, simulationBox.inverseCell.cz})
  {
    if (!isFiniteValue(entry))
    {
      throw std::runtime_error("[PACMAN]: the inverse cell of the simulation box must be finite\n");
    }
  }

  std::vector<Atom> fractionalAtoms(cartesianFrameworkAtoms.begin(), cartesianFrameworkAtoms.end());
  for (std::size_t i = 0; i < fractionalAtoms.size(); ++i)
  {
    const double3 p = fractionalAtoms[i].position;
    if (!isFiniteValue(p.x) || !isFiniteValue(p.y) || !isFiniteValue(p.z))
    {
      throw std::runtime_error(std::format("[PACMAN]: atom {} has a non-finite position\n", i));
    }
    fractionalAtoms[i].position = wrapFractionalClean(simulationBox.inverseCell * p);
  }
  computePACMANChargesFractional(forceField, simulationBox, fractionalAtoms, model);
  for (std::size_t i = 0; i < cartesianFrameworkAtoms.size(); ++i)
  {
    cartesianFrameworkAtoms[i].charge = fractionalAtoms[i].charge;
  }
}
