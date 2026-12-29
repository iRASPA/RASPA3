module;

module pacman_charge;

import std;

import double3;
import double3x3;
import finite_value;
import stringutils;
import atom;
import forcefield;
import simulationbox;

extern "C"
{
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

struct LinearLayer
{
  std::size_t inFeatures{};
  std::size_t outFeatures{};
  std::vector<float> weightT{};  // stored row-major as [inFeatures, outFeatures] for contiguous SIMD FMA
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
  LinearLayer phiE0;  // 384 -> 128
  LinearLayer phiE2;  // 128 -> 128
  LinearLayer phiE4;  // 128 -> 128
  LinearLayer phiV0;  // 256 -> 128
  LinearLayer phiV2;  // 128 -> 128
  LinearLayer phiV4;  // 128 -> 128
  BatchNormLayer bnV;
};

struct SemiFullGNWeights
{
  double normalizerMean{};
  double normalizerStd{};
  LinearLayer nodeEmbedding;  // 104 -> 128
  LinearLayer edgeEmbedding;  // 31 -> 128
  std::array<GraphConvWeights, kNumGraphConvLayers> convs{};
  LinearLayer atomNbrFeaEmbedding;  // 256 -> 128
  LinearLayer phiPosLinear;         // 128 -> 512 (with fixed z=0 feature_embedding bias folded in)
  BatchNormLayer phiPosBn;          // 512
  LinearLayer conv0;                // (64 * 3) -> 512
  BatchNormLayer conv1Bn;           // 512
  LinearLayer conv3;                // (512 * 3) -> 512
  BatchNormLayer conv4Bn;           // 512
  LinearLayer conv6;                // (512 * 3) -> 256
  LinearLayer conv8;                // (256 * 3) -> 256
  LinearLayer conv10;               // (256 * 4) -> 1
};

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
    w.convs[l].phiE0 = reader.readQuantLinear(3 * kHiddenDim, kHiddenDim);
    w.convs[l].phiE2 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].phiE4 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].phiV0 = reader.readQuantLinear(2 * kHiddenDim, kHiddenDim);
    w.convs[l].phiV2 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].phiV4 = reader.readQuantLinear(kHiddenDim, kHiddenDim);
    w.convs[l].bnV = reader.readBatchNorm(kHiddenDim);
  }

  w.atomNbrFeaEmbedding = reader.readQuantLinear(2 * kHiddenDim, kHiddenDim);
  w.phiPosLinear = reader.readQuantLinear(kHiddenDim, 512);
  w.phiPosBn = reader.readBatchNorm(512);

  w.conv0 = reader.readQuantLinear(64 * 3, 512);
  w.conv1Bn = reader.readBatchNorm(512);
  w.conv3 = reader.readQuantLinear(512 * 3, 512);
  w.conv4Bn = reader.readBatchNorm(512);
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
  // Unpacked once per requested model and reused across subsequent CIF reads in the same process.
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

void applyLinear(const float *input, std::size_t rows, const LinearLayer &layer, float *output, bool applyLeakyRelu)
{
  const std::size_t inDim = layer.inFeatures;
  const std::size_t outDim = layer.outFeatures;
  const float *wT = layer.weightT.data();
  const float *bias = layer.bias.data();

  for (std::size_t r = 0; r < rows; ++r)
  {
    float *outRow = output + r * outDim;
    std::copy_n(bias, outDim, outRow);
    const float *inRow = input + r * inDim;
    for (std::size_t k = 0; k < inDim; ++k)
    {
      const float x = inRow[k];
      if (x == 0.0f) continue;
      const float *wRow = wT + k * outDim;
      for (std::size_t o = 0; o < outDim; ++o)
      {
        outRow[o] += x * wRow[o];
      }
    }
    if (applyLeakyRelu)
    {
      for (std::size_t o = 0; o < outDim; ++o)
      {
        if (outRow[o] < 0.0f) outRow[o] *= kLeakyReluSlope;
      }
    }
  }
}

void applyBatchNorm2D(float *data, std::size_t rows, const BatchNormLayer &bn, bool applyLeakyRelu)
{
  const std::size_t channels = bn.channels;
  const float *scale = bn.scale.data();
  const float *shift = bn.shift.data();
  for (std::size_t r = 0; r < rows; ++r)
  {
    float *row = data + r * channels;
    for (std::size_t c = 0; c < channels; ++c)
    {
      float v = row[c] * scale[c] + shift[c];
      if (applyLeakyRelu && v < 0.0f) v *= kLeakyReluSlope;
      row[c] = v;
    }
  }
}

// Applies Conv1d(inCh -> outCh, kernelSize=K, stride=1, padding=pad) on input [N, inCh, L] -> output [N, outCh, L_out],
// optionally followed by BatchNorm1d(outCh) and LeakyReLU(0.2).
std::vector<float> applyConv1d(const std::vector<float> &input, std::size_t numAtoms, std::size_t inCh,
                               std::size_t lengthIn, std::size_t kernelSize, std::size_t pad,
                               const LinearLayer &convLinear, const BatchNormLayer *bn, bool applyLeakyRelu)
{
  const std::size_t paddedLen = lengthIn + 2 * pad;
  const std::size_t lengthOut = paddedLen - kernelSize + 1;
  const std::size_t outCh = convLinear.outFeatures;
  std::vector<float> output(numAtoms * outCh * lengthOut);
  std::vector<float> patch(inCh * kernelSize);
  std::vector<float> convOut(outCh);

  const float *wT = convLinear.weightT.data();
  const float *bias = convLinear.bias.data();

  for (std::size_t n = 0; n < numAtoms; ++n)
  {
    const float *inSample = input.data() + n * inCh * lengthIn;
    float *outSample = output.data() + n * outCh * lengthOut;

    for (std::size_t t = 0; t < lengthOut; ++t)
    {
      for (std::size_t c = 0; c < inCh; ++c)
      {
        const float *inChannel = inSample + c * lengthIn;
        float *patchRow = patch.data() + c * kernelSize;
        for (std::size_t k = 0; k < kernelSize; ++k)
        {
          const std::size_t pos = t + k;
          if (pos < pad || pos >= pad + lengthIn)
          {
            patchRow[k] = 0.0f;
          }
          else
          {
            patchRow[k] = inChannel[pos - pad];
          }
        }
      }

      std::copy_n(bias, outCh, convOut.data());
      const std::size_t patchDim = inCh * kernelSize;
      for (std::size_t p = 0; p < patchDim; ++p)
      {
        const float x = patch[p];
        if (x == 0.0f) continue;
        const float *wRow = wT + p * outCh;
        for (std::size_t o = 0; o < outCh; ++o)
        {
          convOut[o] += x * wRow[o];
        }
      }

      if (bn != nullptr)
      {
        for (std::size_t o = 0; o < outCh; ++o)
        {
          convOut[o] = convOut[o] * bn->scale[o] + bn->shift[o];
        }
      }
      if (applyLeakyRelu)
      {
        for (std::size_t o = 0; o < outCh; ++o)
        {
          if (convOut[o] < 0.0f) convOut[o] *= kLeakyReluSlope;
        }
      }
      for (std::size_t o = 0; o < outCh; ++o)
      {
        outSample[o * lengthOut + t] = convOut[o];
      }
    }
  }
  return output;
}

double3 wrapFractionalClean(const double3 &raw)
{
  double3 s = double3::fract(raw);
  if (s.x < 1.0e-12 || 1.0 - s.x < 1.0e-12) s.x = 0.0;
  if (s.y < 1.0e-12 || 1.0 - s.y < 1.0e-12) s.y = 0.0;
  if (s.z < 1.0e-12 || 1.0 - s.z < 1.0e-12) s.z = 0.0;
  return s;
}

void averageAndReplaceByRoundedKey(std::vector<double> &values, int decimals)
{
  std::unordered_map<std::string, std::pair<double, std::size_t>> groups;
  groups.reserve(values.size());
  std::vector<std::string> keys(values.size());

  for (std::size_t i = 0; i < values.size(); ++i)
  {
    // Normalize -0.000 / -0.00 so values rounding to zero of either sign share one group key, as in Python (-0.0 == 0.0)
    keys[i] = (decimals == 3) ? std::format("{:.3f}", values[i]) : std::format("{:.2f}", values[i]);
    if (keys[i] == "-0.000")
      keys[i] = "0.000";
    else if (keys[i] == "-0.00")
      keys[i] = "0.00";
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

  const double3 widths = simulationBox.perpendicularWidths();
  if (!isFiniteValue(widths.x) || !isFiniteValue(widths.y) || !isFiniteValue(widths.z) || !(widths.x > 0.0) ||
      !(widths.y > 0.0) || !(widths.z > 0.0))
  {
    throw std::runtime_error("[PACMAN]: simulation box must have finite positive perpendicular widths\n");
  }

  std::vector<std::size_t> atomicNumbers(numAtoms);
  std::vector<double3> fracCoords(numAtoms);
  std::vector<double3> cartCoords(numAtoms);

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
    atomicNumbers[i] = atomicNumber;
    fracCoords[i] = wrapFractionalClean(rawPos);
    cartCoords[i] = simulationBox.cell * fracCoords[i];
  }

  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    for (std::size_t j = i + 1; j < numAtoms; ++j)
    {
      const double3 dr = simulationBox.applyPeriodicBoundaryConditions(cartCoords[i] - cartCoords[j]);
      if (double3::dot(dr, dr) < 1.0e-3 * 1.0e-3)
      {
        throw std::runtime_error(
            std::format("[PACMAN]: atoms {} ('{}') and {} ('{}') are less than 0.001 A apart; coincident atoms are not "
                        "supported\n",
                        i, forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[i].type)].name, j,
                        forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[j].type)].name));
      }
    }
  }

  // Exact triclinic lattice-shift bound via Cauchy-Schwarz on reciprocal basis vectors:
  // |(df_x + u)| <= r_cut / width_x, and |df_x| < 1 => |u| <= ceil(r_cut / width_x) + 1.
  const long long nu = static_cast<long long>(std::ceil(kCutoffRadius / widths.x)) + 1;
  const long long nv = static_cast<long long>(std::ceil(kCutoffRadius / widths.y)) + 1;
  const long long nw = static_cast<long long>(std::ceil(kCutoffRadius / widths.z)) + 1;

  struct ShiftEntry
  {
    double3 shiftCart;
    bool isOrigin;
  };
  std::vector<ShiftEntry> shifts;
  shifts.reserve(static_cast<std::size_t>((2 * nu + 1) * (2 * nv + 1) * (2 * nw + 1)));
  for (long long u = -nu; u <= nu; ++u)
  {
    for (long long v = -nv; v <= nv; ++v)
    {
      for (long long w = -nw; w <= nw; ++w)
      {
        shifts.push_back(
            {simulationBox.cell * double3(static_cast<double>(u), static_cast<double>(v), static_cast<double>(w)),
             (u == 0 && v == 0 && w == 0)});
      }
    }
  }

  struct NeighborCandidate
  {
    double distance;
    std::size_t neighborIndex;
  };

  std::vector<std::size_t> edgeSrc;
  std::vector<std::size_t> edgeDst;
  std::vector<double> edgeDist;
  std::vector<float> invDegree(numAtoms, 0.0f);
  edgeSrc.reserve(numAtoms * 48);
  edgeDst.reserve(numAtoms * 48);
  edgeDist.reserve(numAtoms * 48);

  std::vector<NeighborCandidate> candidates;
  const double cutoffSq = kCutoffRadius * kCutoffRadius;

  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    candidates.clear();
    const double3 &ri = cartCoords[i];
    for (const ShiftEntry &shift : shifts)
    {
      for (std::size_t j = 0; j < numAtoms; ++j)
      {
        if (shift.isOrigin && j == i) continue;
        const double3 dr = (cartCoords[j] + shift.shiftCart) - ri;
        const double d2 = double3::dot(dr, dr);
        if (d2 < 1.0e-3 * 1.0e-3)
        {
          throw std::runtime_error(
              std::format("[PACMAN]: atoms {} ('{}') and {} ('{}') are less than 0.001 A apart; coincident atoms are "
                          "not supported\n",
                          i, forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[i].type)].name, j,
                          forceField.pseudoAtoms[static_cast<std::size_t>(fractionalFrameworkAtoms[j].type)].name));
        }
        if (d2 <= cutoffSq)
        {
          candidates.push_back({std::sqrt(d2), j});
        }
      }
    }

    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const NeighborCandidate &a, const NeighborCandidate &b)
                     {
                       if (a.distance != b.distance) return a.distance < b.distance;
                       return a.neighborIndex < b.neighborIndex;
                     });

    const std::size_t kept = std::min(candidates.size(), kMaxNeighbors);
    if (kept > 0)
    {
      invDegree[i] = 1.0f / static_cast<float>(kept);
    }
    for (std::size_t k = 0; k < kept; ++k)
    {
      edgeSrc.push_back(i);
      edgeDst.push_back(candidates[k].neighborIndex);
      edgeDist.push_back(candidates[k].distance);
    }
  }

  const std::size_t numEdges = edgeSrc.size();

  // Node input features: [101 one-hot element vector, 3 fractional coordinates]
  std::vector<float> atomFeaIn(numAtoms * kAtomFeatureInputDim, 0.0f);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    float *row = atomFeaIn.data() + i * kAtomFeatureInputDim;
    row[atomicNumbers[i]] = 1.0f;
    row[101] = static_cast<float>(fracCoords[i].x);
    row[102] = static_cast<float>(fracCoords[i].y);
    row[103] = static_cast<float>(fracCoords[i].z);
  }

  // Edge input features: Gaussian distance expansion exp(-(d - mu_k)^2 / 0.2^2), mu_k = 0.2 * k, k = 0..30
  std::vector<float> nbrFeaIn(numEdges * kEdgeFeatureInputDim, 0.0f);
  for (std::size_t e = 0; e < numEdges; ++e)
  {
    float *row = nbrFeaIn.data() + e * kEdgeFeatureInputDim;
    const double d = edgeDist[e];
    for (std::size_t k = 0; k < kEdgeFeatureInputDim; ++k)
    {
      const double diff = d - 0.2 * static_cast<double>(k);
      row[k] = static_cast<float>(std::exp(-(diff * diff) / 0.04));
    }
  }

  const SemiFullGNWeights &w = cachedWeights(model);

  std::vector<float> atomFea(numAtoms * kHiddenDim);
  applyLinear(atomFeaIn.data(), numAtoms, w.nodeEmbedding, atomFea.data(), false);

  std::vector<float> nbrFea(numEdges * kHiddenDim);
  if (numEdges > 0)
  {
    applyLinear(nbrFeaIn.data(), numEdges, w.edgeEmbedding, nbrFea.data(), false);
  }

  std::vector<float> totalNbrFea(numEdges * 3 * kHiddenDim);
  std::vector<float> ekBufA(numEdges * kHiddenDim);
  std::vector<float> ekBufB(numEdges * kHiddenDim);
  std::vector<float> rhoEV(numAtoms * kHiddenDim);
  std::vector<float> totalNodeFea(numAtoms * 2 * kHiddenDim);
  std::vector<float> viBufA(numAtoms * kHiddenDim);
  std::vector<float> viBufB(numAtoms * kHiddenDim);

  for (std::size_t l = 0; l < kNumGraphConvLayers; ++l)
  {
    const GraphConvWeights &conv = w.convs[l];
    std::fill(rhoEV.begin(), rhoEV.end(), 0.0f);

    if (numEdges > 0)
    {
      for (std::size_t e = 0; e < numEdges; ++e)
      {
        float *dst = totalNbrFea.data() + e * 3 * kHiddenDim;
        std::copy_n(atomFea.data() + edgeSrc[e] * kHiddenDim, kHiddenDim, dst);
        std::copy_n(atomFea.data() + edgeDst[e] * kHiddenDim, kHiddenDim, dst + kHiddenDim);
        std::copy_n(nbrFea.data() + e * kHiddenDim, kHiddenDim, dst + 2 * kHiddenDim);
      }

      applyLinear(totalNbrFea.data(), numEdges, conv.phiE0, ekBufA.data(), true);
      applyLinear(ekBufA.data(), numEdges, conv.phiE2, ekBufB.data(), true);
      applyLinear(ekBufB.data(), numEdges, conv.phiE4, ekBufA.data(), false);

      for (std::size_t e = 0; e < numEdges; ++e)
      {
        const std::size_t src = edgeSrc[e];
        const float scale = invDegree[src];
        float *rhoRow = rhoEV.data() + src * kHiddenDim;
        const float *ekRow = ekBufA.data() + e * kHiddenDim;
        for (std::size_t c = 0; c < kHiddenDim; ++c)
        {
          rhoRow[c] += ekRow[c] * scale;
        }
      }
    }

    for (std::size_t i = 0; i < numAtoms; ++i)
    {
      float *dst = totalNodeFea.data() + i * 2 * kHiddenDim;
      std::copy_n(atomFea.data() + i * kHiddenDim, kHiddenDim, dst);
      std::copy_n(rhoEV.data() + i * kHiddenDim, kHiddenDim, dst + kHiddenDim);
    }

    applyLinear(totalNodeFea.data(), numAtoms, conv.phiV0, viBufA.data(), true);
    applyLinear(viBufA.data(), numAtoms, conv.phiV2, viBufB.data(), true);
    applyLinear(viBufB.data(), numAtoms, conv.phiV4, viBufA.data(), false);
    applyBatchNorm2D(viBufA.data(), numAtoms, conv.bnV, false);

    for (std::size_t e = 0; e < numEdges; ++e)
    {
      float *nfRow = nbrFea.data() + e * kHiddenDim;
      const float *ekRow = ekBufA.data() + e * kHiddenDim;
      for (std::size_t c = 0; c < kHiddenDim; ++c)
      {
        nfRow[c] += ekRow[c];
      }
    }

    for (std::size_t i = 0; i < numAtoms; ++i)
    {
      float *afRow = atomFea.data() + i * kHiddenDim;
      const float *viRow = viBufA.data() + i * kHiddenDim;
      for (std::size_t c = 0; c < kHiddenDim; ++c)
      {
        afRow[c] += viRow[c];
      }
    }
  }

  // Final layer edge pooling: ek_sum[i] = sum_{e: src(e)==i} nbrFea[e] / num_nbrs[i]
  std::fill(rhoEV.begin(), rhoEV.end(), 0.0f);
  for (std::size_t e = 0; e < numEdges; ++e)
  {
    const std::size_t src = edgeSrc[e];
    const float scale = invDegree[src];
    float *sumRow = rhoEV.data() + src * kHiddenDim;
    const float *nfRow = nbrFea.data() + e * kHiddenDim;
    for (std::size_t c = 0; c < kHiddenDim; ++c)
    {
      sumRow[c] += nfRow[c] * scale;
    }
  }

  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    float *dst = totalNodeFea.data() + i * 2 * kHiddenDim;
    std::copy_n(atomFea.data() + i * kHiddenDim, kHiddenDim, dst);
    std::copy_n(rhoEV.data() + i * kHiddenDim, kHiddenDim, dst + kHiddenDim);
  }

  std::vector<float> atomNbrEmb(numAtoms * kHiddenDim);
  applyLinear(totalNodeFea.data(), numAtoms, w.atomNbrFeaEmbedding, atomNbrEmb.data(), false);

  // phi_pos: Linear(128 -> 512) + BatchNorm1d(512) + LeakyReLU(0.2), viewed as [N, 64, 8]
  std::vector<float> convTensor(numAtoms * 512);
  applyLinear(atomNbrEmb.data(), numAtoms, w.phiPosLinear, convTensor.data(), false);
  applyBatchNorm2D(convTensor.data(), numAtoms, w.phiPosBn, true);

  // 1D convolution readout head: [N,64,8] -> [N,512,6] -> [N,512,4] -> [N,256,4] -> [N,256,4] -> [N,1,1]
  convTensor = applyConv1d(convTensor, numAtoms, 64, 8, 3, 0, w.conv0, &w.conv1Bn, true);
  convTensor = applyConv1d(convTensor, numAtoms, 512, 6, 3, 0, w.conv3, &w.conv4Bn, true);
  convTensor = applyConv1d(convTensor, numAtoms, 512, 4, 3, 1, w.conv6, nullptr, true);
  convTensor = applyConv1d(convTensor, numAtoms, 256, 4, 3, 1, w.conv8, nullptr, true);
  convTensor = applyConv1d(convTensor, numAtoms, 256, 4, 4, 0, w.conv10, nullptr, false);

  std::vector<double> charges(numAtoms);
  for (std::size_t i = 0; i < numAtoms; ++i)
  {
    charges[i] = static_cast<double>(convTensor[i]) * w.normalizerStd + w.normalizerMean;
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
}

void PACMANCharge::computePACMANCharges(const ForceField &forceField, const SimulationBox &simulationBox,
                                        std::span<Atom> cartesianFrameworkAtoms, Model model)
{
  if (cartesianFrameworkAtoms.empty()) return;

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
