module;

module pair_interactions;

import std;

std::optional<std::size_t> PairInteractions::findType(const std::string& name) const
{
  std::vector<std::string>::const_iterator match = std::find(this->names.begin(), this->names.end(), name);
  if (match == this->names.end()) return std::nullopt;

  return static_cast<std::size_t>(std::distance(this->names.begin(), match));
}

std::string PairInteractions::reachabilityProbe(const std::string& surfaceProbe) const
{
  const std::optional<std::size_t> helium = this->findType("probe-He");
  const std::optional<std::size_t> surface = this->findType(surfaceProbe);
  if (!helium.has_value()) return surfaceProbe;
  if (!surface.has_value()) return "probe-He";
  return this->radius(helium.value()) > this->radius(surface.value()) ? surfaceProbe : "probe-He";
}

void PairInteractions::refuseEnergyOf(std::size_t row, std::size_t column) const
{
  throw std::runtime_error(
      std::format("The van der Waals interaction of '{}' with '{}' is of the form '{}'; the energy routes of the "
                  "structural analyses evaluate the Lennard-Jones 12-6 pair only, truncated or shifted at the "
                  "cutoff\n",
                  names[row], names[column], otherForms[row * numberOfTypes + column]));
}

void PairInteractions::refuseSizeOf(std::size_t type) const
{
  throw std::runtime_error(
      std::format("The van der Waals interaction of '{}' with itself is of the form '{}', which has no size to "
                  "read the radius of the atom from; the geometric routes of the structural analyses take the "
                  "atoms for hard spheres\n",
                  names[type], otherForms[type * numberOfTypes + type]));
}

PairInteractions PairInteractions::withSizesScaledBy(double factor) const
{
  PairInteractions scaled = *this;
  for (PairParameters &pair : scaled.parameters) pair.sizeParameter *= factor;
  return scaled;
}

namespace
{
double lennardJonesShift(double strength, double size, double cutOff)
{
  if (!(cutOff > 0.0) || !(size > 0.0) || !(strength > 0.0)) return 0.0;
  const double ratio = size / cutOff;
  const double ratio3 = ratio * ratio * ratio;
  const double ratio6 = ratio3 * ratio3;
  return 4.0 * strength * (ratio6 * ratio6 - ratio6);
}
}  // namespace

std::size_t PairInteractions::addSphericalProbe(std::string name, double strength, double size, std::string form)
{
  if (name.empty()) name = "custom";
  if (!form.empty() && this->otherForms.empty())
  {
    this->otherForms.assign(this->numberOfTypes * this->numberOfTypes, std::string{});
  }

  const bool shifted =
      std::ranges::any_of(this->parameters, [](const PairParameters &pair) { return pair.shift != 0.0; });

  auto mix = [&](double strengthOther, double sizeOther) -> PairParameters
  {
    PairParameters pair;
    pair.strengthParameter = std::sqrt(std::max(0.0, strength * strengthOther));
    // a pair without strength (a site with epsilon 0, or a probe of none) has no interaction, not an
    // energy-less pair with a size the energy routes would read as a contact wall
    if (!(pair.strengthParameter > 0.0)) return PairParameters{};
    pair.sizeParameter = 0.5 * (size + sizeOther);
    if (shifted) pair.shift = lennardJonesShift(pair.strengthParameter, pair.sizeParameter, this->cutOffVDW);
    return pair;
  };

  // The probe is mixed with the pair each type has with itself. A type whose own pair is of another form has no
  // size and strength to mix with, or those of another potential: the pair with the probe carries the name of
  // that form, and is refused where its energy is asked for (it was no interaction, or a 12-6 pair, in silence).
  // A probe that is of another form itself has every pair of its own of that form at the least.
  const auto formWith = [this, &form](std::size_t types, std::size_t other) -> std::string
  {
    if (otherForms.empty()) return {};
    return otherForms[other * types + other].empty() ? form : otherForms[other * types + other];
  };

  if (std::optional<std::size_t> existing = this->findType(name); existing.has_value())
  {
    const std::size_t probe = existing.value();
    this->charges[probe] = 0.0;
    if (!this->otherForms.empty())
    {
      for (std::size_t other = 0; other < this->numberOfTypes; ++other)
      {
        const std::string formOfPair = other == probe ? form : formWith(this->numberOfTypes, other);
        this->otherForms[probe * this->numberOfTypes + other] = formOfPair;
        this->otherForms[other * this->numberOfTypes + probe] = formOfPair;
      }
    }
    for (std::size_t other = 0; other < this->numberOfTypes; ++other)
    {
      PairParameters pair =
          (other == probe) ? PairParameters{size, strength, shifted ? lennardJonesShift(strength, size, this->cutOffVDW) : 0.0}
                           : mix(this->parameters[other * this->numberOfTypes + other].strengthParameter,
                                 this->parameters[other * this->numberOfTypes + other].sizeParameter);
      this->parameters[probe * this->numberOfTypes + other] = pair;
      this->parameters[other * this->numberOfTypes + probe] = pair;
    }
    return probe;
  }

  const std::size_t oldTypes = this->numberOfTypes;
  const std::size_t newTypes = oldTypes + 1;
  std::vector<PairParameters> expanded(newTypes * newTypes);

  for (std::size_t row = 0; row < oldTypes; ++row)
  {
    for (std::size_t column = 0; column < oldTypes; ++column)
    {
      expanded[row * newTypes + column] = this->parameters[row * oldTypes + column];
    }
  }

  if (!this->otherForms.empty())
  {
    std::vector<std::string> forms(newTypes * newTypes);
    for (std::size_t row = 0; row < oldTypes; ++row)
    {
      for (std::size_t column = 0; column < oldTypes; ++column)
      {
        forms[row * newTypes + column] = this->otherForms[row * oldTypes + column];
      }
    }
    for (std::size_t other = 0; other < oldTypes; ++other)
    {
      forms[oldTypes * newTypes + other] = formWith(oldTypes, other);
      forms[other * newTypes + oldTypes] = formWith(oldTypes, other);
    }
    forms[oldTypes * newTypes + oldTypes] = form;
    this->otherForms = std::move(forms);
  }

  this->names.push_back(name);
  this->charges.push_back(0.0);
  this->numberOfTypes = newTypes;
  this->parameters = std::move(expanded);

  const std::size_t probe = oldTypes;
  for (std::size_t other = 0; other < newTypes; ++other)
  {
    PairParameters pair =
        (other == probe)
            ? PairParameters{size, strength, shifted ? lennardJonesShift(strength, size, this->cutOffVDW) : 0.0}
            : mix(this->parameters[other * newTypes + other].strengthParameter,
                  this->parameters[other * newTypes + other].sizeParameter);
    this->parameters[probe * newTypes + other] = pair;
    this->parameters[other * newTypes + probe] = pair;
  }
  return probe;
}
