module;

export module bond_dipole_definition;

import std;
import archive;
import finite_value;
import double3;
import json;
import units;

/// Permanent moment from A to B, in internal units. The input magnitude is signed and in Debye.
export struct BondDipoleDefinition
{
  std::size_t A, B;
  double magnitude;

  bool validFor(std::size_t atomCount) const
  {
    return A < atomCount && B < atomCount && A != B && validMagnitude(magnitude);
  }

  // The Ewald self term uses the squared moment even for an isolated molecule.
  static bool validMagnitude(double value) { return isFiniteValue(value) && isFiniteValue(value * value); }

  static std::optional<double> fromDebye(double moment)
  {
    const double value = moment / Units::DebyeConversionFactor;
    if (!validMagnitude(value)) return std::nullopt;
    return value;
  }

  bool operator==(const BondDipoleDefinition&) const = default;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const BondDipoleDefinition& d)
  {
    return archive << d.A << d.B << d.magnitude;
  }
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, BondDipoleDefinition& d)
  {
    return archive >> d.A >> d.B >> d.magnitude;
  }
};

export struct BondDipoleSite
{
  double3 position, moment;
  std::size_t a, b;
  // RASPA3 couples whole molecules. Keep the unscaled moment even at zero coupling for dS/dlambda.
  double scaling{1.0};
  std::uint8_t groupId{0};
};

export namespace Interactions::BondDipoles
{
// Sum over permanent moments only. The caller supplies any sign or coupling weight.
inline double selfEnergy(double alpha, double sumSquaredMoments)
{
  return -(2.0 / 3.0) * Units::CoulombicConversionFactor * std::numbers::inv_sqrtpi * alpha * alpha * alpha *
         sumSquaredMoments;
}

// Framework endpoint charges and bonds sharing an endpoint are excluded in the
// primary cell. Guest exclusions instead cover the entire molecule.
inline bool endpoint(const auto& bond, std::size_t atom) { return bond.a == atom || bond.b == atom; }
inline bool sharesEndpoint(const auto& bond, const auto& other)
{
  return endpoint(bond, other.a) || endpoint(bond, other.b);
}
}  // namespace Interactions::BondDipoles

export inline std::vector<BondDipoleDefinition> readBondDipoles(const nlohmann::basic_json<nlohmann::raspa_map>& data,
                                                                std::size_t count)
{
  std::vector<BondDipoleDefinition> result;
  if (!data.contains("BondDipoles")) return result;
  const auto& dipoles = data["BondDipoles"];
  if (!dipoles.is_array()) throw std::runtime_error("BondDipoles must be an array of [A, B, Debye] entries");
  for (const auto& entry : dipoles)
  {
    if (!entry.is_array() || entry.size() != 3 || !entry[0].is_number_integer() || !entry[1].is_number_integer() ||
        !entry[2].is_number())
      throw std::runtime_error("Expected [A, B, Debye] in BondDipoles");
    const auto a = entry[0].get<std::size_t>();
    const auto b = entry[1].get<std::size_t>();
    if (a >= count || b >= count || a == b)
      throw std::runtime_error("BondDipoles requires distinct atom indices within the molecule or unit cell");
    const auto magnitude = BondDipoleDefinition::fromDebye(entry[2].get<double>());
    if (!magnitude) throw std::runtime_error("BondDipoles magnitude or its square is not finite");
    result.push_back({a, b, *magnitude});
  }
  return result;
}
