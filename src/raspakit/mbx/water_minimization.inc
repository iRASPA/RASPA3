// Periodic pure MB-pol. Use native 1B whenever the molecule can deform.
// Do not reuse a dipole solution, charge or gradient from a previous geometry.
#if defined(__ELF__)
extern "C" int raspa_gpu_water_electrostatic_derivatives(
    int, const double*, const double*, const double*, const double*, const double*, const int*, const double*,
    double, double, double, double, int, int, double*, double*, double*, double*) __attribute__((weak));
#else
static constexpr auto raspa_gpu_water_electrostatic_derivatives =
    static_cast<int (*)(int, const double*, const double*, const double*, const double*, const double*, const int*,
                        const double*, double, double, double, double, int, int, double*, double*, double*, double*)>(nullptr);
#endif

static std::optional<double> waterElectrostaticDerivatives(bblock::System& system, bool pcg,
    std::span<double> gradient, std::array<double, 9>& virial, std::array<double, 8>& stats)
{
  if (!raspa_gpu_water_electrostatic_derivatives)
    throw std::runtime_error("CUDA water electrostatic derivatives are unavailable");
  const auto box = system.GetBox();
  const auto params = periodicWaterDerivativeSettings(system, gradient.size());
  const auto n = gradient.size() / 9;
  double alpha{}, density{};
  std::size_t order{};
  system.GetEwaldParamsElectrostatics(alpha, density, order);
  const double cutoff = system.GetRealspaceCutoff();
  // A sheared box, disabled Ewald, or unsupported size cannot be evaluated by the
  // axis-aligned CUDA kernel. Retain the native energy, gradient and virial together.
  // Allow twelve Cartesian components per molecule and one padded block.
  constexpr auto maxWaters = static_cast<std::size_t>(std::numeric_limits<int>::max() - 128) / 12;
  if (n >= maxWaters || order != 6 || !(alpha > 0) || !(cutoff > 0) || system.GetDipoleMethod() != "cg" ||
      !(system.GetDipoleTolerance() > 0) || system.GetMaxIterationsDipoles() <= 0 ||
      system.GetMaxIterationsDipoles() >= std::numeric_limits<int>::max() ||
      box[0] <= 2*cutoff || box[4] <= 2*cutoff || box[8] <= 2*cutoff)
    return {};
  for (auto k : {1, 2, 3, 5, 6, 7})
    if (std::abs(box[k]) > 1.e-12) return {};
  const auto mesh = params.at("grid_fftdim_elec").get<std::vector<int>>();
  if (mesh.empty()) throw std::invalid_argument(
      "For fixed-cell GPU water derivatives set grid_fftdim_elec explicitly. The native mesh is not rounded silently.");
  if (mesh.size() != 3 || std::ranges::any_of(mesh, [](int k) { return k < 6 || k % 2; }))
    return {};

  struct Mesh : helpme::PMEInstance<double>
  {
    const double* coefficients()
    {
      updateInfluenceFunction();
      return cachedInfluenceFunction_.data();
    }
    const double* cachedCoefficients() const { return cachedInfluenceFunction_.data(); }
  };
  struct CachedMesh
  {
    std::unique_ptr<Mesh> pme;
    std::vector<int> mesh;
    double alpha{};
    std::array<double, 3> lengths{};
    bool setupValid{};
    bool influenceValid{};
  };
  thread_local CachedMesh cachedMesh;
  const std::array<double, 3> lengths{box[0], box[4], box[8]};
  if (!cachedMesh.setupValid || !cachedMesh.pme || cachedMesh.mesh != mesh || cachedMesh.alpha != alpha)
  {
    cachedMesh.setupValid = false;
    cachedMesh.influenceValid = false;
    auto fresh = std::make_unique<Mesh>();
    fresh->SetFFTDimension(mesh);
    fresh->setup(1, alpha, 6, mesh[0], mesh[1], mesh[2], 1, 0);
    if (fresh->GetFFTDimension() != mesh) return {};
    cachedMesh.pme = std::move(fresh);
    cachedMesh.mesh = mesh;
    cachedMesh.alpha = alpha;
    cachedMesh.setupValid = true;
  }
  const double* influence = nullptr;
  if (!cachedMesh.influenceValid || cachedMesh.lengths != lengths)
  {
    cachedMesh.influenceValid = false;
    cachedMesh.pme->setLatticeVectors(lengths[0], lengths[1], lengths[2], 90, 90, 90, Mesh::LatticeType::XAligned);
    influence = cachedMesh.pme->coefficients();
    cachedMesh.lengths = lengths;
    cachedMesh.influenceValid = true;
  }
  else
  {
    influence = cachedMesh.pme->cachedCoefficients();
  }

  // The charges of MBX are those of these coordinates, also in a system that is used again for a next geometry:
  // the engine sets the cell (SetPBC) after the coordinates, the one-body term that precedes this call sets it
  // again, and SetPBC of MBX 1.4.0 ends by placing the M sites and computing the Partridge-Schwenke charges anew
  // (SetVSites, SetCharges). They are the charges the native electrostatics would use.
  const auto xyz = system.GetXyz();
  const auto q = system.GetCharges();
  const auto pol = system.GetPolarizabilities();
  const auto factor = system.GetPolarizabilityFactors();
  if (xyz.size() != 12*n || q.size() != 4*n || pol.size() != 4*n || factor.size() != 4*n)
    throw std::runtime_error("Unexpected water site layout in electrostatic derivatives");
  struct DerivativeScratch
  {
    std::vector<double> phi, g, v, dq, currentQ, bySite;
  };
  thread_local DerivativeScratch scratch;
  auto& phi = scratch.phi;
  auto& g = scratch.g;
  auto& v = scratch.v;
  auto& dq = scratch.dq;
  auto& currentQ = scratch.currentQ;
  auto& bySite = scratch.bySite;
  phi.assign(4 * n, 0.0);
  g.assign(12 * n, 0.0);
  v.assign(9, 0.0);
  dq.assign(27 * n, 0.0);
  currentQ.assign(4 * n, 0.0);
  bySite.resize(12 * n);
  constexpr double coulomb = MBXGuestEwald::coulomb;
  std::array<double, 4> result{};
  const int status = raspa_gpu_water_electrostatic_derivatives(static_cast<int>(n), xyz.data(), q.data(),
      pol.data(), factor.data(), box.data(), mesh.data(), influence, cutoff, alpha, coulomb,
      system.GetDipoleTolerance(), static_cast<int>(system.GetMaxIterationsDipoles()), pcg, phi.data(), g.data(),
      v.data(), result.data());
  // Resource refusal precedes the solve and leaves the host accumulators untouched.
  if (status == 2) return {};
  if (status) throw std::runtime_error(std::format("Water electrostatic gradient failed (status {})", status));
  for (double& x : g) x *= coulomb;
  for (double& x : v) x *= coulomb;
  // MBX computes the geometry derivatives of the Partridge-Schwenke charges
  // in the real-atom frame. M is linear in the real O,H,H coordinates.
  systools::RedistributeVirtGrads2Real("h2o", n, 0, g);
  // (called for the derivatives 'dq' alone, which the system does not hand out: 'currentQ' is the same function of
  // the same coordinates as 'q' above, in the same layout and unit, and is not used)
  systools::SetCharges(xyz, currentQ, "h2o", n, 4, 0, dq, nlohmann::json{});
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t k = 0; k < 12; ++k) bySite[k*n+i] = xyz[12*i+k];
  systools::ChargeDerivativeForce("h2o", n, 0, 0, phi, g, dq, bySite.data(), &v);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t k = 0; k < 9; ++k) gradient[9*i+k] += g[12*i+k];
  for (std::size_t k = 0; k < 9; ++k) virial[k] += v[k];
  ++stats[2];
  std::ranges::copy(result, stats.begin() + 4);
  return result[0] + result[1];
}

static double periodicWaterDerivatives(bblock::System& system, unsigned terms, bool gpuPeriodicWater,
                                       std::atomic_size_t* trimerCalls, std::vector<double>& g,
                                       std::array<double, 9>& v, std::array<double, 8>& stats)
{
  periodicWaterDerivativeSettings(system, g.size());
  const auto native = [&](double energy)
  {
    auto grad = system.GetRealGrads();
    auto vir = system.GetVirial();
    if (grad.size() != g.size() || vir.size() != 9) throw std::runtime_error("Invalid native MBX derivative shape");
    for (std::size_t i = 0; i < g.size(); ++i) g[i] += grad[i];
    for (std::size_t i = 0; i < 9; ++i) v[i] += vir[i];
    return energy;
  };
  double one = native(system.OneBodyEnergy(true));
  double two = (terms & 1u) ? gpuPeriodicWaterDimer(system, g, v) : native(system.TwoBodyEnergy(true));
  if (terms & 1u) ++stats[0];
  double dispersion = (terms & 2u) ? gpuPeriodicWaterDispersion(system, g, v) : native(system.Dispersion(true));
  if (terms & 2u) ++stats[1];
  double four = system.Get4bCutoff() > std::numeric_limits<double>::epsilon() ? native(system.FourBodyEnergy(true)) : 0.0;
  std::optional<double> gpuElec;
  if (terms & 4u)
  {
    gpuElec = waterElectrostaticDerivatives(system, (terms & 8u) != 0, g, v, stats);
    if (!gpuElec) ++stats[3];
  }
  double three = 0;
  double electro = 0;
  if (gpuPeriodicWater)
  {
    const auto box = system.GetBox();
    const auto xyz = system.GetXyz();
    auto ids = system.GetPairList(3, system.Get3bCutoff(), 0, g.size() / 9, false);
    std::future<double> cpu;
    if (!gpuElec) cpu = std::async(std::launch::async, [&system] { return system.Electrostatics(true); });
    three = periodicWaterTrimerDerivatives(box, xyz, ids, g, v, trimerCalls);
    electro = gpuElec ? *gpuElec : native(cpu.get());
  }
  else
  {
    three = native(system.ThreeBodyEnergy(true));
    electro = gpuElec ? *gpuElec : native(system.Electrostatics(true));
  }
  if (!gpuElec)
  {
    stats[4] = system.GetPermanentElectrostaticEnergy();
    stats[5] = system.GetInducedElectrostaticEnergy();
    stats[6] = stats[7] = 0;
  }
  return one + two + three + four + dispersion + electro;
}
