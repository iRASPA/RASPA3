module;

module apollonius_accessibility;

import std;

import double3;
import unit_cell;
import apollonius_network;
import pore_accessibility;

ApolloniusAccessibility ApolloniusAccessibility::create(const UnitCell& unitCell,
                                                        const std::vector<double3>& fractionalPositions,
                                                        const std::vector<double>& radii, double probeRadius)
{
  // (no radii are atoms of no radius, inflated like any others; see 'PoreAccessibility::create')
  if (!radii.empty() && radii.size() != fractionalPositions.size())
  {
    throw std::invalid_argument(std::format("ApolloniusAccessibility: {} radii for {} atoms", radii.size(),
                                            fractionalPositions.size()));
  }
  std::vector<double> inflatedRadii(fractionalPositions.size(), probeRadius);
  for (std::size_t i = 0; i < radii.size(); ++i) inflatedRadii[i] = radii[i] + probeRadius;

  ApolloniusAccessibility result;
  result.diagram = ApolloniusPoreNetwork::create(unitCell, fractionalPositions, inflatedRadii);
  result.accessibility = PoreAccessibility::createFromNetwork(std::move(result.diagram.network),
                                                                 PoreAccessibility::Metric::Clearance, probeRadius);
  return result;
}
