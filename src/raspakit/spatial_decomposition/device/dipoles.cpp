module;

module spatial_decomposition_device_dipoles;

import std;
import bond_dipole_definition;
import interactions_polarization_energy;
import int3;
import double3;
import double3x3;
import atom;
import component;
import molecule;
import forcefield;
import framework;
import vdwparameters;
import spatial_decomposition_pppm;
import units;
import system;
import simulationbox;
import spatial_decomposition_cell_list;
import spatial_decomposition_device_context;
import spatial_decomposition_device_bonded;
import spatial_decomposition_device_mesh;
import spatial_decomposition_device_kernels;

namespace
{
constexpr std::uint32_t excluded = 0x80000000u;

std::string dipoleSource()
{
  return std::format("#define DIPOLE_PARAMETERS 1\n#define DIPOLE_LANES {}u\n", DeviceDipoles::rowLanes) +
         deviceKernelDoubleFloatSource +
         deviceKernelBondedSource + deviceKernelDipoleSource;
}

template <class T>
void upload(DeviceContext& context, DeviceBufferOwner& buffer, const std::vector<T>& values)
{
  const auto bytes = values.size() * sizeof(T);
  buffer.allocate(context, bytes, DeviceMemory::Device);
  if (bytes) context.write(buffer.get(), 0, bytes, values.data(), true);
}

}  // namespace

void DeviceDipoles::setTopology(DeviceContext& device, const System& system, DeviceMesh& mesh,
                                 std::optional<std::size_t> fixedSites)
{
  context = &device;
  bonds.clear();
  const auto atoms = system.spanOfMoleculeAtoms();
  guestAtoms = static_cast<std::uint32_t>(fixedSites ? system.moleculeData.back().atomIndex : atoms.size());
  mobileStart = guestAtoms + static_cast<std::uint32_t>(fixedSites.value_or(0));
  for (const Molecule& m : system.moleculeData)
    for (const auto& d : system.components[m.componentId].bondDipoles)
    {
      const bool framework = m.atomIndex >= guestAtoms;
      const bool fixed = framework && m.atomIndex + std::max(d.A, d.B) < mobileStart;
      bonds.push_back({static_cast<std::uint32_t>(m.atomIndex + d.A), static_cast<std::uint32_t>(m.atomIndex + d.B),
                       static_cast<float>(d.magnitude), fixed ? 2u : framework ? 1u : 0u});
    }
  if (atoms.size() + bonds.size() >= excluded || pairItems(atoms.size(), bonds.size()) > 0xffffffffu - group)
    throw std::runtime_error("[Device dipoles]: too many sites for 31-bit neighbour indices");
  atomCount = static_cast<std::uint32_t>(atoms.size());
  bondCount = static_cast<std::uint32_t>(bonds.size());
  setFramework(system, mesh);
  const auto& ff = system.forceField;
  // 1 includes guest sources, 2 induces from the framework only.
  polarize = !ff.computePolarization ? 0u : !ff.omitInterPolarization ? 1u : (hostCount || fixedSites) ? 2u : 0u;
  std::vector<float> alphaByAtom(polarize ? std::max(guestAtoms, 1u) : 1u, 0.0f);
  if (polarize)
  {
    for (std::uint32_t i = 0; i < guestAtoms; ++i)
      alphaByAtom[i] = static_cast<float>(Interactions::scaledPolarizability(ff, atoms[i], 1.0));
    if (std::ranges::all_of(alphaByAtom, [](float a) { return a == 0.0f; })) polarize = 0;
  }
  mutual = polarize && ff.mutualPolarization();
  previousIterations = 0;
  residual = 0.0f;
  thole = -1.0f;
  permanentThole = 0.0f;
  if (mutual)
  {
    const auto& options = ff.settings.polarization;
    const bool damp = options.damping != ForceFieldSettings::Polarization::Damping::None;
    thole = damp ? static_cast<float>(options.thole) : 0.0f;
    if (ff.dampPermanentField())
    {
      permanentThole = thole;
      // Packed mobile hosts supply widths but never become PCG unknowns.
      for (std::size_t i = guestAtoms; i < atoms.size(); ++i)
        alphaByAtom.push_back(static_cast<float>(Interactions::scaledPolarizability(ff, atoms[i], 1.0)));
    }
    tolerance = static_cast<float>(options.tolerance);
    iterationLimit = options.maximumIterations;
    if (!(tolerance > 0) || (damp && !(thole > 0)))
      throw std::runtime_error("Mutual polarization parameters outside device precision");
    pcgSites.allocate(device, guestAtoms * 8uz * sizeof(float), DeviceMemory::Device);
    pcgMesh.allocate(device, guestAtoms * 8uz * sizeof(float), DeviceMemory::Device);
    pcgWork.allocate(device, guestAtoms * 16uz * sizeof(float), DeviceMemory::Device);
    pcgState.allocate(device, 8 * sizeof(float), DeviceMemory::Device);
    reductionGroups = static_cast<std::uint32_t>(std::min(256uz, (guestAtoms + 8 * group - 1) / (8 * group)));
    pcgPartials.allocate(device, reductionGroups * (sizeof(float) + sizeof(std::uint32_t)), DeviceMemory::Device);
  }
  // Reciprocal sources are independent of the real-space guest selection.
  // A rigid host supplies its own cached field. A packed host needs a separate solve.
  reciprocalSources = !polarize ? 0u : ff.useEwaldGuestPolarization ? 1u : fixedSites ? 2u : 0u;
  const auto guestBonds = reciprocalSources == 2 ? std::ranges::count(bonds, 0u, &Bond::framework) : 0;
  mesh.setDeviceDipoles(bonds.size(), reciprocalSources == 1, reciprocalSources == 2, static_cast<std::uint32_t>(guestBonds), mutual);
  if (!enabled()) return;
  if (!sitesKernel || (mutual && !reduceKernel))
  {
    std::string source = dipoleSource();
    if (mutual) source += deviceKernelMutualPolarizationSource;
    const auto kernel = [&](const char* name)
    { return context->compileKernel(mutual ? "mutual-dipoles" : "dipoles", source.c_str(), DeviceMath::Strict, name); };
    if (mutual)
    {
      reduceKernel = kernel("pcgReduce");
      prepareKernel = kernel("pcgPrepare");
      applyKernel = kernel("pcgApply");
      finishKernel = kernel("pcgFinish");
    }
    sitesKernel = kernel("dipoleSites");
    pairsKernel = kernel("dipolePairs");
    sampleKernel = kernel("sampleDipolePairs");
    directPolarizationSampleKernel = kernel("sampleDirectPolarization");
    gatherKernel = kernel("dipoleGather");
    fieldKernel = kernel("computeDirectPolarization");
    clearKernel = kernel("clearDipoleBins");
    binKernel = kernel("binDipoleSites");
    scanKernel = kernel("scanDipoleCounts");
    scatterKernel = kernel("scatterDipoleBins");
    sortKernel = kernel("sortDipoleBins");
    rowsKernel = kernel("buildDipoleRows");
  }

  // Bits: charged source, intermolecular probe, framework-only probe, framework charge, mutual probe.
  std::vector<std::uint32_t> roles(atomCount);
  for (std::size_t i = 0; i < atomCount; ++i)
  {
    if (atoms[i].charge != 0.0) roles[i] = i < guestAtoms ? 1u : 9u;
    if (polarize && i < guestAtoms && alphaByAtom[i] != 0.0f) roles[i] |= mutual ? 18u : polarize == 1 ? 2u : 4u;
  }
  upload(device, flags, roles);
  upload(device, alphaBuffer, alphaByAtom);
  induced.allocate(device, alphaByAtom.size() * 4 * sizeof(float), DeviceMemory::Device);
  const auto probeBytes = (reciprocalSources ? guestAtoms : 1u) * 8uz * sizeof(float);
  probes.allocate(device, probeBytes, DeviceMemory::Device);
  probeGradients.allocate(device, probeBytes, DeviceMemory::Device);
  upload(device, definitions, bonds);
  // Prefix counts give the two endpoint slots of each bond without per-atom allocations.
  std::vector<std::uint32_t> starts(1uz + atomCount, 0), partners;
  for (const auto& bond : bonds)
  {
    ++starts[bond.a + 1];
    ++starts[bond.b + 1];
  }
  std::partial_sum(starts.begin(), starts.end(), starts.begin());
  upload(device, endpointOffsets, starts);
  auto cursor = starts;
  partners.resize(2 * bonds.size());
  for (std::uint32_t i = 0; i < bondCount; ++i)
  {
    partners[cursor[bonds[i].a]++] = 2 * i;
    partners[cursor[bonds[i].b]++] = 2 * i + 1;
  }
  upload(device, endpoints, partners);

  // The unwrapped intramolecular exclusions have no cutoff. Preserve them at the start of each row.
  std::vector<std::vector<std::uint32_t>> rows(atoms.size() + bonds.size());
  std::uint32_t first = 0;
  for (const Molecule& m : system.moleculeData)
  {
    const auto end = first + static_cast<std::uint32_t>(system.components[m.componentId].bondDipoles.size());
    for (std::uint32_t i = first; i < end; ++i)
    {
      if (bonds[i].framework)
      {
        // Only endpoint charges and dipoles sharing an endpoint are excluded in a framework.
        const auto& d = bonds[i];
        for (auto a : {d.a, d.b})
        {
          if (d.framework != 2 && atoms[a].charge != 0.0)
          {
            rows[i].push_back(excluded | (bondCount + a));
            rows[bondCount + a].push_back(excluded | i);
          }
          for (const auto endpoint : std::span(partners).subspan(starts[a], starts[a + 1] - starts[a]))
          {
            const auto j = endpoint / 2;
            if (i == j || (d.framework == 2 && bonds[j].framework == 2)) continue;
            if (a == d.b && Interactions::BondDipoles::endpoint(bonds[j], d.a)) continue;
            rows[i].push_back(excluded | j);
          }
        }
        continue;
      }
      for (std::uint32_t j = first; j < end; ++j)
        if (i != j) rows[i].push_back(excluded | j);
      for (std::size_t j = m.atomIndex; j < m.atomIndex + m.numberOfAtoms; ++j)
        if (atoms[j].charge != 0.0 || (reciprocalSources == 1 && alphaByAtom[j] != 0.0f))
        {
          const auto q = bondCount + static_cast<std::uint32_t>(j);
          rows[i].push_back(excluded | q);
          rows[q].push_back(excluded | i);
        }
    }
    if (reciprocalSources == 1 && m.atomIndex < guestAtoms)
    {
      // Exclude primary charge-probe pairs and, for mutual polarization, probe-probe pairs.
      for (std::size_t a = m.atomIndex; a < m.atomIndex + m.numberOfAtoms; ++a)
        for (std::size_t b = m.atomIndex; b < a; ++b)
          if ((alphaByAtom[a] != 0.0f && atoms[b].charge != 0.0) ||
              (alphaByAtom[b] != 0.0f && atoms[a].charge != 0.0) ||
              (mutual && alphaByAtom[a] != 0.0f && alphaByAtom[b] != 0.0f))
          {
            rows[bondCount + a].push_back(excluded | (bondCount + static_cast<std::uint32_t>(b)));
            rows[bondCount + b].push_back(excluded | (bondCount + static_cast<std::uint32_t>(a)));
          }
    }
    first = end;
  }
  starts.assign(rows.size() + 1, 0u);
  partners.clear();
  for (std::size_t i = 0; i < rows.size(); ++i)
  {
    partners.append_range(rows[i]);
    if (partners.size() >= std::numeric_limits<std::uint32_t>::max())
      throw std::runtime_error("[Device dipoles]: too many excluded pairs");
    starts[i + 1] = static_cast<std::uint32_t>(partners.size());
  }
  upload(device, exclusionOffsets, starts);
  upload(device, exclusions, partners);
  const auto sources = rows.size() + hostCount;
  if (sources >= excluded) throw std::runtime_error("[Device dipoles]: too many bin entries");
  imageParity.resize(bondCount);
  parity.allocate(device, bondCount * sizeof(std::uint32_t), DeviceMemory::Device);
  buildSites.allocate(device, sources * 4 * sizeof(float), DeviceMemory::Device);
  ranks.allocate(device, sources * sizeof(std::uint32_t), DeviceMemory::Device);
  order.allocate(device, sources * sizeof(std::uint32_t), DeviceMemory::Device);
  offsets.allocate(device, ((hostCount ? 2 : 1) * rows.size() + 1) * sizeof(std::uint32_t), DeviceMemory::Device);
  if (!hostCount) hostSites.allocate(device, 4 * sizeof(float), DeviceMemory::Device);
  sites.allocate(device, 3 * bonds.size() * 4 * sizeof(float), DeviceMemory::Device);
  gradients.allocate(device, (2 * bonds.size() + atoms.size()) * 4 * sizeof(float), DeviceMemory::Device);
  sums.resize(((pairItems(atoms.size(), bonds.size()) + group - 1) / group) * partials);
  partialBuffer.allocate(device, sums.size() * sizeof(float), DeviceMemory::Device);
}

void DeviceDipoles::scan(DeviceBuffer buffer, std::uint32_t count, DeviceBuffer totals, std::uint32_t index)
{
  const DeviceArg args[] = {DeviceArg::of(buffer), DeviceArg::value(count), DeviceArg::of(totals),
                            DeviceArg::value(index)};
  context->launch(scanKernel, args, 1, group);
}

void DeviceDipoles::build(const CellList& cells, const SimulationBox& box, DeviceBuffer positions, DeviceBuffer slots,
                          DeviceBuffer cell, DeviceBuffer counts, std::uint32_t totalIndex)
{
  buildCell = cell;
  const auto rows = atomCount + bondCount, size = rows + hostCount;
  const auto rowCount = hostCount ? rows * 2u : rows;
  // Same reference positions, list lifetime and Verlet guard as the atom list.
  const double hostRadius = hostCount ? cells.skin + std::sqrt(static_cast<double>(hostVDWCutoffSquared)) : 0.0;
  const double radius = 1.e-4 + std::max(cells.listCutoff, hostRadius);
  radiusSquared = static_cast<float>(radius * radius);
  const auto widths = box.perpendicularWidths();
  // The kernels take one image of a guest-host pair, by rounding its fractional separation, which is the nearest
  // one up to half the smallest width of the cell. The cell list holds the cutoffs of the mobile sites to that
  // (CellList::setup), and the van der Waals cutoff of a rigid host is not among them: with a larger one a pair
  // inside cutoff + skin was dropped from the list at its rounded image, and was missing once it came closer.
  if (const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z}); hostCount && hostRadius > halfWidth)
  {
    throw std::runtime_error(std::format(
        "[Device framework]: the framework van der Waals cutoff + skin ({:.3f} A) exceeds half the smallest "
        "perpendicular width of the box ({:.3f} A); reduce 'CutOffFrameworkVDW' or 'VerletSkin', or use more unit "
        "cells\n",
        hostRadius, halfWidth));
  }
  // A sparse box must not allocate a histogram proportional to the empty volume.
  const double limit = std::min(1024.0, std::ceil(std::cbrt(static_cast<double>(size))));
  auto along = [&](double width) { return static_cast<std::uint32_t>(std::clamp(width / radius, 1.0, limit)); };
  gridX = along(widths.x);
  gridY = along(widths.y);
  gridZ = along(widths.z);
  // A 27-cell stencil covering the entire box is cheaper as a single contiguous range.
  if ((gridX <= 3 && gridY <= 3 && gridZ <= 3) || size < 128)
  {
    gridX = 0;
    gridY = gridZ = 1;
  }
  const auto binCount = gridX * gridY * gridZ;
  if (!bins || binCount > binCapacity)
  {
    binCapacity = binCount;
    bins.allocate(*context, (binCount + 1uz) * sizeof(std::uint32_t), DeviceMemory::Device);
  }
  if (!neighbors)
  {
    neighborCapacity = static_cast<std::uint32_t>(std::min<std::size_t>(rows * 32uz, 1uz << 24));
    neighbors.allocate(*context, neighborCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
  }
  std::size_t guestBonds = 0;
  for (const auto& bond : bonds)
  {
    if (bond.framework) break;
    const auto& a = cells.wrap[cells.originalToSorted[bond.a]];
    const auto& b = cells.wrap[cells.originalToSorted[bond.b]];
    imageParity[guestBonds++] =
        static_cast<std::uint32_t>(((a.x ^ b.x) & 1) | (((a.y ^ b.y) & 1) << 1) | (((a.z ^ b.z) & 1) << 2));
  }
  if (guestBonds) context->write(parity.get(), 0, guestBonds * sizeof(std::uint32_t), imageParity.data(), false);
  if (binCount)
  {
    const DeviceArg clear[] = {DeviceArg::of(bins.get()), DeviceArg::value(binCount)};
    context->launch(clearKernel, clear, (binCount + group - 1) / group, group);
  }
  const DeviceArg place[] = {
      DeviceArg::of(positions), DeviceArg::of(slots), DeviceArg::of(definitions.get()), DeviceArg::of(parity.get()),
      DeviceArg::of(hostSites.get()), DeviceArg::of(cell), DeviceArg::of(buildSites.get()), DeviceArg::of(bins.get()),
      DeviceArg::of(ranks.get()), DeviceArg::value(bondCount), DeviceArg::value(rows), DeviceArg::value(size),
      DeviceArg::value(gridX), DeviceArg::value(gridY), DeviceArg::value(gridZ)};
  context->launch(binKernel, place, (size + group - 1) / group, group);
  if (binCount)
  {
    scan(bins.get(), binCount, counts, totalIndex);
    const DeviceArg scatter[] = {DeviceArg::of(buildSites.get()), DeviceArg::of(bins.get()), DeviceArg::of(ranks.get()),
                                 DeviceArg::of(order.get()), DeviceArg::value(size), DeviceArg::value(gridX),
                                 DeviceArg::value(gridY), DeviceArg::value(gridZ)};
    context->launch(scatterKernel, scatter, (size + group - 1) / group, group);
    const DeviceArg sort[] = {DeviceArg::of(bins.get()), DeviceArg::of(order.get()), DeviceArg::value(binCount)};
    context->launch(sortKernel, sort, (binCount + group - 1) / group, group);
  }
  enqueueRows(0);
  scan(offsets.get(), rowCount, counts, totalIndex);
  enqueueRows(1);
}

void DeviceDipoles::enqueueRows(std::uint32_t fill)
{
  const auto rows = atomCount + bondCount, size = rows + hostCount;
  const DeviceArg args[] = {
      DeviceArg::of(buildSites.get()), DeviceArg::of(definitions.get()), DeviceArg::of(flags.get()),
      DeviceArg::of(bins.get()), DeviceArg::of(order.get()), DeviceArg::of(buildCell),
      DeviceArg::of(exclusionOffsets.get()), DeviceArg::of(exclusions.get()), DeviceArg::of(offsets.get()),
      DeviceArg::of(neighbors.get()), DeviceArg::value(bondCount), DeviceArg::value(mobileStart),
      DeviceArg::value(rows), DeviceArg::value(size), DeviceArg::value(gridX), DeviceArg::value(gridY),
      DeviceArg::value(gridZ), DeviceArg::value(radiusSquared), DeviceArg::value(neighborCapacity), DeviceArg::value(fill)};
  context->launch(rowsKernel, args, ((hostCount ? 2uz : 1uz) * rows + group - 1) / group, group);
}

void DeviceDipoles::finishBuild(std::uint32_t needed)
{
  if (needed <= neighborCapacity) return;
  if (needed == std::numeric_limits<std::uint32_t>::max())
    throw std::runtime_error("[Device dipoles]: neighbour table exceeds 32-bit offsets");
  neighborCapacity = needed + std::min(needed / 4, std::numeric_limits<std::uint32_t>::max() - needed);
  neighbors.allocate(*context, neighborCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
  enqueueRows(1);
}

void DeviceDipoles::enqueueSites(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceMesh& mesh,
                                 DeviceBonded& bonded)
{
  const int3 n = mesh.meshSize();
  const std::uint32_t probeCount = reciprocalSources ? guestAtoms : 0u;
  const DeviceArg args[] = {DeviceArg::of(position),
                            DeviceArg::of(relative),
                            DeviceArg::of(slots),
                            DeviceArg::of(definitions.get()),
                            DeviceArg::of(bonded.parametersForStep()),
                            DeviceArg::value(n.x),
                            DeviceArg::value(n.y),
                            DeviceArg::value(n.z),
                            DeviceArg::value(bondCount),
                            DeviceArg::of(sites.get()),
                            DeviceArg::of(mesh.dipoleSites()),
                            DeviceArg::of(probes.get()),
                            DeviceArg::value(probeCount), DeviceArg::of(alphaBuffer.get())};
  const auto count = std::max(probeCount, bondCount);
  if (count) context->launch(sitesKernel, args, (count + group - 1) / group, group);
}

void DeviceDipoles::enqueueField(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force,
                                 DeviceMesh& mesh, DeviceBonded& bonded)
{
  if (!polarize) return;
  const std::uint32_t fieldMode = mutual ? 3u : polarize;
  const int3 n = mesh.meshSize();
  if (hostCount)
    profile.run(*context, profile.hostField, [&] { enqueueFramework(position, slots, relative, mesh, bonded, true); });
  if (reciprocalSources)
    profile.run(*context, profile.probes, [&] {
      mesh.interpolateProbes(probes.get(), probeGradients.get(), position, force, slots, guestAtoms, atomCount);
    });
  const DeviceArg args[] = {
      DeviceArg::of(position),          DeviceArg::of(slots),         DeviceArg::of(bonded.parametersForStep()),
      DeviceArg::of(sites.get()),       DeviceArg::of(offsets.get()), DeviceArg::of(neighbors.get()),
      DeviceArg::of(alphaBuffer.get()), DeviceArg::of(induced.get()), DeviceArg::value(bondCount),
      DeviceArg::value(guestAtoms),     DeviceArg::of(relative),      DeviceArg::of(definitions.get()),
      DeviceArg::of(probes.get()),      DeviceArg::of(probeGradients.get()), DeviceArg::value(reciprocalSources),
      DeviceArg::value(n.x),            DeviceArg::value(n.y),         DeviceArg::value(n.z),
      DeviceArg::of(hostResults.get()), DeviceArg::value(hostAtoms), DeviceArg::value(fieldMode),
      DeviceArg::of(force), DeviceArg::value(permanentThole)};
  profile.run(*context, profile.field, [&] {
    context->launch(fieldKernel, args, (pairItems(guestAtoms, 0) + group - 1) / group, group);
    if (mutual) solveMutual(position, relative, slots, mesh, bonded);
  });
  if (!reciprocalSources) return;
  mesh.enqueueReaction(position, force, probes.get(), guestAtoms, atomCount, &profile, slots,
                       mutual ? probeGradients.get() : DeviceBuffer{});
}

void DeviceDipoles::solveMutual(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots,
                                DeviceMesh& mesh, DeviceBonded& bonded)
{
  const auto n = mesh.meshSize();
  const auto groups = (guestAtoms + group - 1) / group;
  const auto reduce = [&](std::uint32_t mode)
  {
    const DeviceArg args[] = {DeviceArg::of(pcgWork.get()), DeviceArg::of(pcgState.get()), DeviceArg::of(alphaBuffer.get()),
                              DeviceArg::of(induced.get()), DeviceArg::value(guestAtoms), DeviceArg::value(tolerance),
                              DeviceArg::value(mode), DeviceArg::of(pcgPartials.get()), DeviceArg::value(reductionGroups),
                              DeviceArg::of(bonded.parametersForStep()), DeviceArg::value(n.x),
                              DeviceArg::value(n.y), DeviceArg::value(n.z)};
    if (reductionGroups > 1) context->launch(reduceKernel, args, reductionGroups, group);
    context->launch(reduceKernel, args, 1, group);
  };
  const DeviceArg prepare[] = {DeviceArg::of(pcgWork.get()), DeviceArg::of(pcgState.get()), DeviceArg::of(alphaBuffer.get()),
                               DeviceArg::of(probes.get()), DeviceArg::of(pcgSites.get()), DeviceArg::of(bonded.parametersForStep()),
                               DeviceArg::value(guestAtoms), DeviceArg::value(n.x), DeviceArg::value(n.y), DeviceArg::value(n.z)};
  const DeviceArg apply[] = {
      DeviceArg::of(pcgWork.get()), DeviceArg::of(pcgState.get()), DeviceArg::of(alphaBuffer.get()),
      DeviceArg::of(pcgMesh.get()), DeviceArg::of(bonded.parametersForStep()), DeviceArg::of(position),
      DeviceArg::of(relative), DeviceArg::of(slots), DeviceArg::of(offsets.get()), DeviceArg::of(neighbors.get()),
      DeviceArg::of(sites.get()), DeviceArg::value(bondCount), DeviceArg::value(guestAtoms), DeviceArg::value(thole),
      DeviceArg::value(n.x), DeviceArg::value(n.y), DeviceArg::value(n.z)};
  reduce(0);
  // Batch up to the previous solve length. Converged vectors are frozen by the
  // device, so checking less frequently cannot change the stopping criterion.
  // Mirror PcgState in the shared kernel source.
  struct State
  {
    float initial, norm, coefficient, scale, status, iterations, relativeResidual, meshGain;
  } state{};
  static_assert(sizeof(State) == 8 * sizeof(float));
  const auto readState = [&]
  {
    context->read(pcgState.get(), 0, sizeof(state), &state);
    context->finish();
    if (state.status == -3.0f)
      throw std::runtime_error("Mutual polarization requires a larger cell: a guest interacts with its own periodic image");
    if (state.status == -2.0f)
      throw std::runtime_error("Resident mutual polarization PCG fixed-point mesh overflow");
    if (state.status < 0)
      throw std::runtime_error("Resident mutual polarization PCG encountered invalid curvature, residual or direction scale");
  };
  // Avoid a batch of FFTs on the first step and throughout zero-field trajectories.
  if (!previousIterations) readState();
  for (std::size_t submitted = 0; state.status == 0.0f && submitted < iterationLimit;)
  {
    const auto batch = std::min(iterationLimit - submitted, submitted ? 2uz : previousIterations ? previousIterations : 6uz);
    for (std::size_t k = 0; k < batch; ++k)
    {
      context->launch(prepareKernel, prepare, groups, group);
      mesh.enqueueMutualField(pcgSites.get(), pcgMesh.get(), guestAtoms);
      context->launch(applyKernel, apply, groups, group);
      reduce(1);
      reduce(2);
    }
    submitted += batch;
    readState();
  }
  if (state.status != 1.0f)
    throw std::runtime_error(std::format("Resident mutual polarization PCG failed to converge in {} iterations (relative residual {})",
                                         iterationLimit, state.relativeResidual));
  previousIterations = static_cast<std::size_t>(state.iterations);
  residual = state.relativeResidual;
  const DeviceArg finish[] = {DeviceArg::of(pcgWork.get()), DeviceArg::of(induced.get()), DeviceArg::of(probes.get()),
                              DeviceArg::of(probeGradients.get()), DeviceArg::of(bonded.parametersForStep()),
                              DeviceArg::value(guestAtoms), DeviceArg::value(n.x), DeviceArg::value(n.y), DeviceArg::value(n.z)};
  context->launch(finishKernel, finish, groups, group);
}

void DeviceDipoles::enqueueForces(DeviceBuffer position, DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force,
                                  DeviceMesh& mesh, DeviceBonded& bonded)
{
  const int3 n = mesh.meshSize();
  if (hostCount)
    profile.run(*context, profile.hostForces, [&] { enqueueFramework(position, slots, relative, mesh, bonded, false); });
  const DeviceArg args[] = {DeviceArg::of(position),
                            DeviceArg::of(relative),
                            DeviceArg::of(slots),
                            DeviceArg::of(definitions.get()),
                            DeviceArg::of(bonded.parametersForStep()),
                            DeviceArg::value(n.x),
                            DeviceArg::value(n.y),
                            DeviceArg::value(n.z),
                            DeviceArg::value(bondCount),
                            DeviceArg::value(atomCount),
                            DeviceArg::of(sites.get()),
                            DeviceArg::of(mesh.dipoleForces()),
                            DeviceArg::of(bonded.moleculeOfAtom()),
                            DeviceArg::of(bonded.moleculeCenter()),
                            DeviceArg::of(offsets.get()),
                            DeviceArg::of(neighbors.get()),
                            DeviceArg::of(gradients.get()),
                            DeviceArg::of(partialBuffer.get()),
                            DeviceArg::of(induced.get()),
                            DeviceArg::value(polarize),
                            DeviceArg::of(probeGradients.get()),
                            DeviceArg::value(reciprocalSources),
                            DeviceArg::of(hostResults.get()), DeviceArg::value(hostAtoms), DeviceArg::value(guestAtoms),
                            DeviceArg::of(alphaBuffer.get()), DeviceArg::value(thole),
                            DeviceArg::value(permanentThole)};
  profile.run(*context, profile.pairs, [&] { context->launch(pairsKernel, args, sums.size() / partials, group); });
  const DeviceArg gather[] = {DeviceArg::of(slots),
                              DeviceArg::of(endpointOffsets.get()),
                              DeviceArg::of(endpoints.get()),
                              DeviceArg::of(gradients.get()),
                              DeviceArg::value(bondCount),
                              DeviceArg::value(atomCount),
                              DeviceArg::of(force)};
  profile.run(*context, profile.gather, [&] {
    context->launch(gatherKernel, gather, (atomCount + group - 1) / group, group);
  });
}

void DeviceDipoles::enqueueRead()
{
  context->readResult(partialBuffer.get(), sums.size() * sizeof(float), sums.data());
}

void DeviceDipoles::samplePairs(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative, DeviceBonded& bonded,
                                DeviceBuffer species, std::uint32_t start, DeviceBuffer output, std::size_t groups,
                                std::size_t lanes, std::size_t localBytes)
{
  const DeviceArg args[] = {DeviceArg::of(position), DeviceArg::of(slots), DeviceArg::of(definitions.get()),
                            DeviceArg::of(bonded.parametersForStep()), DeviceArg::of(sites.get()),
                            DeviceArg::of(offsets.get()), DeviceArg::of(neighbors.get()), DeviceArg::value(bondCount),
                            DeviceArg::value(start), DeviceArg::value(hostCount), DeviceArg::of(species),
                            DeviceArg::of(gradients.get()), DeviceArg::of(hostResults.get()),
                            DeviceArg::of(output), DeviceArg::of(relative), DeviceArg::local(localBytes)};
  context->launch(sampleKernel, args, groups, lanes);
}

void DeviceDipoles::sampleDirectPolarization(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative,
                                             DeviceBonded& bonded, DeviceBuffer species, std::uint32_t start,
                                             DeviceBuffer output, std::size_t groups, std::size_t lanes,
                                             std::uint32_t columns)
{
  const DeviceArg args[] = {DeviceArg::of(position),
                            DeviceArg::of(slots),
                            DeviceArg::of(bonded.parametersForStep()),
                            DeviceArg::of(sites.get()),
                            DeviceArg::of(offsets.get()),
                            DeviceArg::of(neighbors.get()),
                            DeviceArg::of(induced.get()),
                            DeviceArg::value(bondCount),
                            DeviceArg::value(guestAtoms),
                            DeviceArg::of(relative),
                            DeviceArg::of(definitions.get()),
                            DeviceArg::value(reciprocalSources),
                            DeviceArg::value(polarize),
                            DeviceArg::of(species),
                            DeviceArg::value(start),
                            DeviceArg::value(columns),
                            DeviceArg::of(output),
                            DeviceArg::local(columns * lanes * sizeof(float))};
  context->launch(directPolarizationSampleKernel, args, groups, lanes);
}

void DeviceDipoles::collect(double& charge, double& exclusion, double& polarization,
                            double3x3& strain, double& hostVDW, double& hostCharge, double& hostFourier, double& intraCoulomb,
                            std::span<const float> compact) const
{
  double result[partials]{};
  partialRows().sum(result, sums, compact);
  if (result[11] != 0.0) throw std::runtime_error("[Device dipoles]: coincident bond endpoints");
  polarization += result[12];
  if (guestAtoms < atomCount)
    intraCoulomb += result[13];
  else
    hostVDW += result[13];
  hostCharge += result[14];
  hostFourier += result[15];
  charge += result[0];
  exclusion += result[1];
  strain +=
      double3x3(result[2], result[3], result[4], result[5], result[6], result[7], result[8], result[9], result[10]);
}

void DeviceDipoles::setFramework(const System& system, DeviceMesh& mesh)
{
  hostCount = 0;
  hostAtoms = static_cast<std::uint32_t>(system.numberOfFrameworkAtoms);
  hostResults.allocate(*context, (hostAtoms ? 5 * (atomCount + bondCount) : 1uz) * 4 * sizeof(float), DeviceMemory::Device);
  if (!hostAtoms) return;
  const auto& ff = system.forceField;
  const auto atoms = system.spanOfFrameworkAtoms();
  const auto& dipoles = system.framework->bondDipoles;
  if (atoms.size() + dipoles.size() > std::numeric_limits<std::uint32_t>::max() / 2)
    throw std::runtime_error("[Device framework]: too many sites for 32-bit offsets");
  const auto splineOrder = mesh.interpolationOrder();
  const auto source = std::format("#define MESH_ORDER {}\n", splineOrder) + deviceKernelSplineSource +
                      dipoleSource() + deviceKernelFrameworkSource;
  frameworkKernel = context->compileKernel(std::format("framework{}", splineOrder), source.c_str(), DeviceMath::Strict,
                                            "frameworkPairs");
  upload(*context, hostGrid, PPPM::frameworkPotential(system.simulationBox, ff.EwaldAlpha, mesh.meshSize(), splineOrder,
                                                     Units::CoulombicConversionFactor, atoms, dipoles));

  using Row = std::array<float, 4>;
  const auto row = [](double3 v, double w) -> Row
  { return {static_cast<float>(v.x), static_cast<float>(v.y), static_cast<float>(v.z), static_cast<float>(w)}; };
  hostCount = static_cast<std::uint32_t>(atoms.size() + dipoles.size());
  std::vector<Row> sources;
  for (const Atom& a : atoms)
  {
    if (a.scalingVDW != 1.0)
      throw std::runtime_error("[Device framework]: expected fully coupled framework sites");
    sources.push_back(row(a.position, a.charge * a.scalingCoulomb));
    sources.push_back(row({}, a.type));
  }
  for (const auto& d : dipoles)
  {
    sources.push_back(row(d.position, 0.0));
    sources.push_back(row(d.scaling * d.moment, 0.0));
  }
  // Keep the low parts for the same strict cutoff decision as mobile sites.
  for (std::size_t i = 0; i < hostCount; ++i)
  {
    const auto& hi = sources[2 * i];
    const auto position = i < atoms.size() ? atoms[i].position : dipoles[i - atoms.size()].position;
    const double3 rounded(static_cast<double>(hi[0]), static_cast<double>(hi[1]), static_cast<double>(hi[2]));
    // The unused low-coordinate lane holds the permanent source width.
    const auto alpha = [&](std::size_t j) { return Interactions::scaledPolarizability(ff, atoms[j], 1.0); };
    const auto index = i < atoms.size() ? i : i - atoms.size();
    const double width = i < atoms.size() ? alpha(i) : 0.5 * (alpha(dipoles[index].a) + alpha(dipoles[index].b));
    sources.push_back(row(position - rounded, width));
  }
  upload(*context, hostSites, sources);
  types = static_cast<std::uint32_t>(ff.pseudoAtoms.size());
  hostVDWCutoffSquared = static_cast<float>(ff.cutOffFrameworkVDW * ff.cutOffFrameworkVDW);
  std::vector<Row> lj(types * types);
  std::vector<std::uint32_t> guestTypes;
  std::vector<bool> present(types), prepared(types);
  for (const Atom& a : atoms) present[a.type] = true;
  for (const Atom& guest : system.spanOfMoleculeAtoms())
  {
    guestTypes.push_back(guest.type);
    if (prepared[guest.type]) continue;
    prepared[guest.type] = true;
    for (std::uint32_t j = 0; j < types; ++j)
    {
      if (!present[j]) continue;
      const auto& params = ff(guest.type, j);
      if (params.type == VDWParameters::Type::None) continue;
      if (params.type != VDWParameters::Type::LennardJones)
        throw std::runtime_error("[Device framework]: expected Lennard-Jones or None for framework-guest pairs");
      const auto v = params.parameters;
      if (!(v.y > 0.0)) continue;
      lj[guest.type * types + j] = row({4.0 * v.x, v.y * v.y, params.shift}, 0.0);
    }
  }
  upload(*context, atomTypes, guestTypes);
  upload(*context, hostLJ, lj);
}

void DeviceDipoles::enqueueFramework(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer relative, DeviceMesh& mesh, DeviceBonded& bonded,
                                      bool fieldOnly)
{
  const auto n = mesh.meshSize();
  const std::uint32_t mode = fieldOnly ? 1u : polarize ? 2u : 0u;
  const DeviceArg args[] = {
      DeviceArg::of(position), DeviceArg::of(slots), DeviceArg::of(sites.get()), DeviceArg::of(bonded.parametersForStep()),
      DeviceArg::of(hostSites.get()), DeviceArg::of(offsets.get()), DeviceArg::of(neighbors.get()),
      DeviceArg::of(hostGrid.get()), DeviceArg::of(hostLJ.get()), DeviceArg::of(atomTypes.get()),
      DeviceArg::of(induced.get()), DeviceArg::of(hostResults.get()), DeviceArg::value(bondCount),
      DeviceArg::value(atomCount), DeviceArg::value(hostAtoms), DeviceArg::value(types), DeviceArg::value(mode),
      DeviceArg::value(hostVDWCutoffSquared), DeviceArg::value(n.x), DeviceArg::value(n.y), DeviceArg::value(n.z),
      DeviceArg::of(relative), DeviceArg::value(hostCount), DeviceArg::of(alphaBuffer.get()),
      DeviceArg::value(permanentThole)};
  context->launch(frameworkKernel, args, (atomCount + bondCount + group - 1) / group, group);
}
