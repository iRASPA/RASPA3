// Native MBX determines cluster membership and supplies water parameters in input order.
// These routines update the caller's derivatives only after a complete CUDA evaluation.
#if defined(__ELF__)
extern "C" int raspa_gpu_water_dimer_batch_gradient_virial(unsigned int, const double*, double*) __attribute__((weak));
extern "C" int raspa_gpu_water_dispersion_gradient(int, const double*, const double*, const int*, int, double,
                                                   double, const double*, double*, double*, double*) __attribute__((weak));
#else
static constexpr auto raspa_gpu_water_dimer_batch_gradient_virial =
    static_cast<int (*)(unsigned int, const double*, double*)>(nullptr);
static constexpr auto raspa_gpu_water_dispersion_gradient =
    static_cast<int (*)(int, const double*, const double*, const int*, int, double, double, const double*,
                        double*, double*, double*)>(nullptr);
#endif

static auto periodicWaterDerivativeSettings(bblock::System& system, std::size_t coordinates)
{
  const auto monomers = system.GetMonId();
  const auto params = system.GetJsonConfig().at("MBX");
  if (std::strcmp(MBX_VERSION, "1.4.0") != 0 || coordinates % 9 || coordinates / 9 != monomers.size() ||
      monomers.empty() || !std::ranges::all_of(monomers, [](const auto& id) { return id == "h2o"; }) ||
      system.GetBox().size() != 9 || params.at("monomers_file") != "" || params.at("nonbonded_file") != "" ||
      params.at("connectivity_file") != "" ||
      // (monomers handed to the force-field terms, "ff_mons", are not those of the built-in model: the other
      // built-in paths refuse them, and here the MB-pol derivatives were evaluated for them without a word)
      !system.GetFFMons().empty())
    throw std::invalid_argument("CUDA water derivatives require periodic pure water with the built-in MB-pol parameters");
  return params;
}

static double gpuPeriodicWaterDimer(bblock::System& system, std::span<double> gradient, std::array<double, 9>& virial)
{
  periodicWaterDerivativeSettings(system, gradient.size());
  if (raspa_co2_clusters::ignoredHomogeneousTerm(system.Get2bIgnorePoly(), 2, "h2o")) return 0.0;
  for (const auto& pair : system.GetTTMnrgPairs())
    if (pair.first == "h2o" && pair.second == "h2o")
      throw std::invalid_argument("CUDA MB-pol dimer derivatives require the native water-water polynomial");
  if (!raspa_gpu_water_dimer_batch_gradient_virial)
    throw std::runtime_error("CUDA periodic water dimer gradient/virial entry point is unavailable");

  const auto box = system.GetBox();
  const auto inverse = InvertUnitCell(box);
  const auto xyz = system.GetRealXyz();
  const auto waters = gradient.size() / 9;
  const auto indices = system.GetPairList(2, system.Get2bCutoff(), 0, waters, false);
  if (xyz.size() != gradient.size() || indices.size() % 2 ||
      std::ranges::any_of(indices, [waters](std::size_t i) { return i >= waters; }))
    throw std::runtime_error("Invalid native MBX dimer list or real-site coordinates");

  const std::size_t dimers = indices.size() / 2;
  if (!dimers)
  {
    if (raspa_gpu_water_dimer_batch_gradient_virial(0, nullptr, nullptr))
      throw std::runtime_error("No CUDA device available for periodic water dimer derivatives");
    return 0.0;
  }
  constexpr std::size_t maxBatch = 2048;
  const auto batch = std::min(maxBatch, dimers);
  std::vector<double> first(9 * batch), second(9 * batch), packed(18 * batch), rows(28 * batch);
  std::vector<double> termGradient(gradient.size());
  std::array<double, 9> termVirial{};
  double energy{};
  for (std::size_t start = 0; start < dimers; start += batch)
  {
    const auto count = std::min(batch, dimers - start);
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto pair = 2 * (start + i);
      std::copy_n(xyz.data() + 9 * indices[pair], 9, first.data() + 9 * i);
      std::copy_n(xyz.data() + 9 * indices[pair + 1], 9, second.data() + 9 * i);
    }
    systools::GetCloseDimerImage(box, inverse, 3, 3, count, first.data(), second.data());
    for (std::size_t i = 0; i < count; ++i)
    {
      std::copy_n(first.data() + 9 * i, 9, packed.data() + 18 * i);
      std::copy_n(second.data() + 9 * i, 9, packed.data() + 18 * i + 9);
    }
    const int status = raspa_gpu_water_dimer_batch_gradient_virial(static_cast<unsigned int>(count), packed.data(), rows.data());
    if (status) throw std::runtime_error(std::format("CUDA periodic water dimer derivatives failed (status {})", status));
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto* row = rows.data() + 28 * i;
      energy += row[0];
      for (std::size_t m = 0; m < 2; ++m)
        for (std::size_t k = 0; k < 9; ++k)
          termGradient[9 * indices[2 * (start + i) + m] + k] += row[1 + 9 * m + k];
      for (std::size_t k = 0; k < 9; ++k) termVirial[k] += row[19 + k];
    }
  }
  if (!isFiniteDouble(energy) || !std::ranges::all_of(termGradient, isFiniteDouble) ||
      !std::ranges::all_of(termVirial, isFiniteDouble))
    throw std::runtime_error("Nonfinite CUDA water dimer energy or derivatives");
  for (std::size_t i = 0; i < gradient.size(); ++i) gradient[i] += termGradient[i];
  for (std::size_t i = 0; i < 9; ++i) virial[i] += termVirial[i];
  return energy;
}

static double gpuPeriodicWaterDispersion(bblock::System& system, std::span<double> gradient, std::array<double, 9>& virial)
{
  const auto params = periodicWaterDerivativeSettings(system, gradient.size());
  if (!raspa_gpu_water_dispersion_gradient)
    throw std::runtime_error("CUDA periodic water dispersion gradient/virial entry point is unavailable");
  const auto excluded = params.at("ignore_dispersion").get<std::vector<std::vector<std::string>>>();
  if (raspa_co2_clusters::ignoredHomogeneousTerm(excluded, 2, "h2o"))
    throw std::invalid_argument("CUDA periodic dispersion does not support water-water dispersion exclusions");
  const auto mesh = params.at("grid_fftdim_disp").get<std::vector<int>>();
  if (mesh.size() != 3 || std::ranges::any_of(mesh, [](int n) { return n <= 0; }))
    throw std::invalid_argument("CUDA periodic dispersion requires explicit positive grid_fftdim_disp dimensions");
  const auto waters = gradient.size() / 9;
  const auto xyz = system.GetRealXyz();
  const auto c6 = system.GetRealC6lr();
  const auto box = system.GetBox();
  double alpha{}, density{};
  std::size_t order{};
  system.GetEwaldParamsDispersion(alpha, density, order);
  const double cutoff = system.GetRealspaceCutoff();
  if (waters > static_cast<std::size_t>(std::numeric_limits<int>::max()) || xyz.size() != gradient.size() ||
      c6.size() != 3 * waters || order > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      !isFiniteDouble(alpha) || !(alpha > 0.0) || !isFiniteDouble(cutoff) || !(cutoff > 0.0))
    throw std::invalid_argument("Unsupported periodic water dispersion parameters or site layout");
  for (std::size_t i = 0; i < c6.size(); ++i)
    if (!isFiniteDouble(c6[i]) || c6[i] != c6[i % 3])
      throw std::invalid_argument("CUDA periodic dispersion requires identical O,H,H long-range coefficients in each water");

  std::vector<double> termGradient(gradient.size());
  std::array<double, 9> termVirial{};
  double energy{};
  const int status = raspa_gpu_water_dispersion_gradient(static_cast<int>(waters), xyz.data(), box.data(), mesh.data(),
                                                         static_cast<int>(order), alpha, cutoff, c6.data(), &energy,
                                                         termGradient.data(), termVirial.data());
  if (status) throw std::runtime_error(std::format("CUDA periodic water dispersion derivatives failed (status {})", status));
  if (!isFiniteDouble(energy) || !std::ranges::all_of(termGradient, isFiniteDouble) ||
      !std::ranges::all_of(termVirial, isFiniteDouble))
    throw std::runtime_error("Nonfinite CUDA water dispersion energy or derivatives");
  for (std::size_t i = 0; i < gradient.size(); ++i) gradient[i] += termGradient[i];
  for (std::size_t i = 0; i < 9; ++i) virial[i] += termVirial[i];
  return energy;
}
