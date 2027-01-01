#include <nanobind/stl/chrono.h>
#include <nanobind/stl/complex.h>
#include <nanobind/ndarray.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/tuple.h>

import std;

import int3;
import double2;
import double3;
import double4;
import double3x3;
import units;
import finite_value;
import bond_dipole_definition;
import interactions_bond_dipole;
import atom;
import cif_reader;
import simulationbox;
import pseudo_atom;
import vdwparameters;
import forcefield;
import running_energy;
import mc_moves_probabilities;
import mc_moves_move_types;
import move_statistics;
import mc_moves_statistics;
import framework;
import blocking_pockets;
import component;
import system;
import randomnumbers;
import monte_carlo;
import molecular_dynamics;
import simulation_schedule;
import input_reader;
import property_loading;
import energy_dudlambda;
import energy_status;
import sample_movies;
import property_energy;
import average_energy_type;
import property_energy_histogram;
import property_number_of_molecules_histogram;
import property_lambda_probability_histogram;
import property_density_grid;
import property_number_of_molecules_evolution;
import property_volume_evolution;
import property_widom;
import property_gibbs_widom;
import connectivity_table;
import intra_molecular_potentials;
import property_pressure;
import equation_of_states;
import property_conserved_energy_evolution;
import thermostat;
import property_enthalpy;
import property_partial_molar_properties;
import property_conventional_rdf;
import property_rdf;
import mean_squared_displacement_data;
import property_msd;
import velocity_autocorrelation_function_data;
import property_vacf;
import property_temperature;
import property_simulationbox;
import thermobarostat;
import minimization_cell_layout;
import archive;
import threadpool;
import spatial_decomposition_settings;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import inversion_bend_potential;
import torsion_potential;
import bond_bond_potential;
import bond_bend_potential;
import bond_torsion_potential;
import bend_bend_potential;
import bend_torsion_potential;
import van_der_waals_potential;
import coulomb_potential;
import cmap_potential;
import chiral_center;
import fragment_graph;
import fragment;
import json;
import stringutils;
import molecule_property_settings;
import property_molecule_properties;
import property_molecule_shape;
import property_molecule_backbone;
import property_end_to_end_acf;
import property_elastic_constants_fluctuation;
import property_radical_waiting_times;
import property_polymer_chains;
import write_lammps_data;
import reaction;
import reactions;
import partition_function;

template <typename T>
std::pair<T, T>& operator*=(std::pair<T, T>& p, const double& s)
{
    p.first *= s;
    p.second *= s;
    return p;
}

template <typename T>
std::pair<T, T>& operator*=(const double& s, std::pair<T, T>& p)
{
    p.first *= s;
    p.second *= s;
    return p;
}

template <typename U, typename T>
std::vector<T> operator*(std::vector<U> v, const T& scalar)
{
  for (auto& element : v)
  {
    element *= scalar;
  }
  return v;
}

template <typename U, typename T>
std::vector<T> operator*(const U& scalar, std::vector<T> v)
{
  for (auto& element : v)
  {
    element *= scalar;
  }
  return v;
}

template<typename T>
std::pair<T, T> operator*(const double& a, const std::pair<T, T>& b)
{
  return std::make_pair(a * b.first, a * b.second);
}

template<typename T>
std::pair<T, T> operator*(const double2& a, const std::pair<T, T>& b)
{
  return std::make_pair(a.x * b.first, a.y * b.second);
}

namespace nanobind {
namespace detail {

// The conversion of one Python number inside a caster. 'from_python' is noexcept, and nanobind::cast throws for a
// number that does not fit (10**20 for an int, 10**400 for a float): the exception left the caster and ended the
// interpreter in std::terminate. Here it is a failed conversion, a TypeError for the caller.
template <typename Source, typename Number>
bool castNumberNoThrow(const Source &source, Number &number) noexcept
{
  try
  {
    number = nanobind::cast<Number>(source);
    return true;
  }
  catch (...)
  {
    PyErr_Clear();
    return false;
  }
}

// The whole conversion of a Python object inside a caster, for the same reason: the length, the iteration and the
// items of a sequence are calls into Python that can fail. An array of NumPy without dimensions passes for a sequence
// and has no length, and a class may raise from '__len__' or '__getitem__': both ended the interpreter.
template <typename Conversion>
bool convertNoThrow(Conversion &&conversion) noexcept
{
  try
  {
    return conversion();
  }
  catch (...)
  {
    PyErr_Clear();
    return false;
  }
}

template <>
struct type_caster<int3> 
{
  // This macro inserts a lot of boilerplate code and sets the type hint.
  // `io_name` is used to specify different type hints for arguments and return values.
  // The signature of our negate function would then look like:
  // `negate(Sequence[float]) -> tuple[float, float]`
  NB_TYPE_CASTER(int3, io_name("Sequence[int]", "tuple[int, int, int]"));

  // C++ -> Python: convert `Point2D` to `tuple[float, float]`. The second and third arguments
  // are used to indicate the return value policy and parent object (for
  // return_value_policy::reference_internal) and are often ignored by custom casters.
  // The return value should reflect the type hint specified by the second argument of `io_name`.
  static handle from_cpp(const int3 &number, rv_policy /* policy */, cleanup_list * /* cleanup */) noexcept
  {
      return nanobind::make_tuple(number.x, number.y, number.z).release();
  }

  // Python -> C++: convert a `PyObject` into a `int3` and return false upon failure. The
  // second argument indicates whether implicit conversions should be allowed.
  // The accepted types should reflect the type hint specified by the first argument of
  // `io_name`.
  bool from_python(handle src, uint8_t /* flags */, cleanup_list * /* cleanup */) noexcept
  {
    return convertNoThrow([&] { return convert(src); });
  }

  bool convert(handle src)
  {
    // Check if handle is a Sequence
    if (!nanobind::isinstance<nanobind::sequence>(src)) 
    {
      return false;
    }
    auto seq = nanobind::borrow<nanobind::sequence>(src);
    // Check if exactly two values are in the Sequence
    if (nanobind::len(seq) != 3) 
    {
      return false;
    }
    // Check if each element is either an int
    for (auto item : seq)
    {
      if (!nanobind::isinstance<nanobind::int_>(item))
      {
        return false;
      }
    }
    if (!castNumberNoThrow(seq[0], value.x)) return false;
    if (!castNumberNoThrow(seq[1], value.y)) return false;
    if (!castNumberNoThrow(seq[2], value.z)) return false;
    return true;
  }
};


template <>
struct type_caster<double3>
{
public:
  // Sets positional type hints for Python tooling
  NB_TYPE_CASTER(double3, io_name("Sequence[float] | float", "tuple[float, float, float]"));

  static handle from_cpp(const double3 &number, rv_policy /* policy */, cleanup_list * /* cleanup */) noexcept
  {
    return nanobind::make_tuple(number.x, number.y, number.z).release();
  }

  // Python -> C++
  bool from_python(handle src, uint8_t /* flags */, cleanup_list * /* cleanup */) noexcept
  {
    return convertNoThrow([&] { return convert(src); });
  }

  bool convert(handle src)
  {
    // Case 1: Single scalar value passed directly (e.g., 5.0 -> [5.0, 5.0, 5.0])
    if (nanobind::isinstance<nanobind::float_>(src) || nanobind::isinstance<nanobind::int_>(src))
    {
      // Fixed: Functional-style nanobind::cast
      double scalar{};
      if (!castNumberNoThrow(src, scalar)) return false;
      value.x = scalar;
      value.y = scalar;
      value.z = scalar;
      return true;
    }

    // Case 2: Sequence container passed down
    if (nanobind::isinstance<nanobind::sequence>(src))
    {
      auto seq = nanobind::borrow<nanobind::sequence>(src);

      // Sub-case A: Single-element sequence (e.g., [5.0] -> [5.0, 5.0, 5.0])
      if (nanobind::len(seq) == 1)
      {
        auto item = seq[0];
        if (!nanobind::isinstance<nanobind::float_>(item) && !nanobind::isinstance<nanobind::int_>(item))
        {
          return false;
        }

        double scalar{};

        if (!castNumberNoThrow(item, scalar)) return false;
        value.x = scalar;
        value.y = scalar;
        value.z = scalar;
        return true;
      }

      // Sub-case B: Full three-element sequence (e.g., [1.0, 2.0, 3.0])
      if (nanobind::len(seq) == 3)
      {
        for (auto item : seq)
        {
          if (!nanobind::isinstance<nanobind::float_>(item) && !nanobind::isinstance<nanobind::int_>(item))
          {
            return false;
          }
        }

        // Fixed: Functional-style nanobind::cast on indexed sequence elements
        if (!castNumberNoThrow(seq[0], value.x)) return false;
        if (!castNumberNoThrow(seq[1], value.y)) return false;
        if (!castNumberNoThrow(seq[2], value.z)) return false;
        return true;
      }
    }

    return false;
  }
};

// A 3x3 matrix crosses as three sequences of three numbers, the box vectors a, b and c (the columns of the cell
// matrix), and comes back as three tuples the same way. Without it the SimulationBox(double3x3) constructor could
// not be called from Python at all.
template <>
struct type_caster<double3x3>
{
 public:
  NB_TYPE_CASTER(double3x3, io_name("Sequence[Sequence[float]]",
                                    "tuple[tuple[float, float, float], "
                                    "tuple[float, float, float], tuple[float, float, float]]"));

  static handle from_cpp(const double3x3& m, rv_policy /* policy */, cleanup_list* /* cleanup */) noexcept
  {
    return nanobind::make_tuple(nanobind::make_tuple(m.ax, m.ay, m.az), nanobind::make_tuple(m.bx, m.by, m.bz),
                                nanobind::make_tuple(m.cx, m.cy, m.cz))
        .release();
  }

  bool from_python(handle src, uint8_t /* flags */, cleanup_list * /* cleanup */) noexcept
  {
    return convertNoThrow([&] { return convert(src); });
  }

  bool convert(handle src)
  {
    if (!nanobind::isinstance<nanobind::sequence>(src)) return false;
    auto rows = nanobind::borrow<nanobind::sequence>(src);
    if (nanobind::len(rows) != 3) return false;
    double entries[3][3];
    for (std::size_t vector = 0; vector < 3; ++vector)
    {
      auto row = rows[vector];
      if (!nanobind::isinstance<nanobind::sequence>(row)) return false;
      auto items = nanobind::borrow<nanobind::sequence>(row);
      if (nanobind::len(items) != 3) return false;
      for (std::size_t component = 0; component < 3; ++component)
      {
        auto item = items[component];
        if (!nanobind::isinstance<nanobind::float_>(item) && !nanobind::isinstance<nanobind::int_>(item)) return false;
        if (!castNumberNoThrow(item, entries[vector][component])) return false;
      }
    }
    value = double3x3(double3(entries[0][0], entries[0][1], entries[0][2]),
                      double3(entries[1][0], entries[1][1], entries[1][2]),
                      double3(entries[2][0], entries[2][1], entries[2][2]));
    return true;
  }
};

template <>
struct type_caster<double4>
{
public:
  // Sets positional type hints for Python tooling
  NB_TYPE_CASTER(double4, io_name("Sequence[float] | float", "tuple[float, float, float, float]"));

  static handle from_cpp(const double4 &number, rv_policy /* policy */, cleanup_list * /* cleanup */) noexcept
  {
    return nanobind::make_tuple(number.x, number.y, number.z, number.w).release();
  }

  // Python -> C++
  bool from_python(handle src, uint8_t /* flags */, cleanup_list * /* cleanup */) noexcept
  {
    return convertNoThrow([&] { return convert(src); });
  }

  bool convert(handle src)
  {
    // Case 1: Single scalar value passed directly (e.g., 5.0 -> [5.0, 5.0, 5.0])
    if (nanobind::isinstance<nanobind::float_>(src) || nanobind::isinstance<nanobind::int_>(src))
    {
      // Fixed: Functional-style nanobind::cast
      double scalar{};
      if (!castNumberNoThrow(src, scalar)) return false;
      value.x = scalar;
      value.y = scalar;
      value.z = scalar;
      value.w = scalar;
      return true;
    }

    // Case 2: Sequence container passed down
    if (nanobind::isinstance<nanobind::sequence>(src))
    {
      auto seq = nanobind::borrow<nanobind::sequence>(src);

      // Sub-case A: Single-element sequence (e.g., [5.0] -> [5.0, 5.0, 5.0])
      if (nanobind::len(seq) == 1)
      {
        auto item = seq[0];
        if (!nanobind::isinstance<nanobind::float_>(item) && !nanobind::isinstance<nanobind::int_>(item))
        {
          return false;
        }

        double scalar{};

        if (!castNumberNoThrow(item, scalar)) return false;
        value.x = scalar;
        value.y = scalar;
        value.z = scalar;
        value.w = scalar;
        return true;
      }

      // Sub-case B: Full three-element sequence (e.g., [1.0, 2.0, 3.0])
      if (nanobind::len(seq) == 4)
      {
        for (auto item : seq)
        {
          if (!nanobind::isinstance<nanobind::float_>(item) && !nanobind::isinstance<nanobind::int_>(item))
          {
            return false;
          }
        }

        // Fixed: Functional-style nanobind::cast on indexed sequence elements
        if (!castNumberNoThrow(seq[0], value.x)) return false;
        if (!castNumberNoThrow(seq[1], value.y)) return false;
        if (!castNumberNoThrow(seq[2], value.z)) return false;
        if (!castNumberNoThrow(seq[3], value.w)) return false;
        return true;
      }
    }

    return false;
  }
};


} // namespace detail
} // namespace nanobind


// The move types under the names they have in Python. The probability of a move goes by the lower-case name with
// '_probability' appended ('translation_probability' for TRANSLATION).
const std::vector<std::pair<const char*, Move::Types>> moveTypeNames = {
    {"TRANSLATION", Move::Types::Translation},
    {"RANDOM_TRANSLATION", Move::Types::RandomTranslation},
    {"ROTATION", Move::Types::Rotation},
    {"RANDOM_ROTATION", Move::Types::RandomRotation},
    {"TRANSLATION_SMART_MC", Move::Types::TranslationSmartMC},
    {"TRANSLATION_SMART_MC_ALL", Move::Types::TranslationSmartMCAll},
    {"ROTATION_SMART_MC", Move::Types::RotationSmartMC},
    {"ROTATION_SMART_MC_ALL", Move::Types::RotationSmartMCAll},
    {"TRANSLATION_ROTATION_SMART_MC", Move::Types::TranslationRotationSmartMC},
    {"VOLUME_CHANGE", Move::Types::VolumeChange},
    {"ANISOTROPIC_VOLUME_CHANGE", Move::Types::AnisotropicVolumeChange},
    {"REINSERTION_CBMC", Move::Types::ReinsertionCBMC},
    {"PARTIAL_REINSERTION_CBMC", Move::Types::PartialReinsertionCBMC},
    {"IDENTITY_CHANGE_CBMC", Move::Types::IdentityChangeCBMC},
    {"IDENTITY_SWITCH_CBMC", Move::Types::IdentitySwitchCBMC},
    {"SWAP", Move::Types::Swap},
    {"SWAP_CBMC", Move::Types::SwapCBMC},
    {"SWAP_CFCMC", Move::Types::SwapCFCMC},
    {"SWAP_CBCFCMC", Move::Types::SwapCBCFCMC},
    {"GIBBS_VOLUME", Move::Types::GibbsVolume},
    {"GIBBS_SWAP_CBMC", Move::Types::GibbsSwapCBMC},
    {"GIBBS_CONVENTIONAL_CFCMC", Move::Types::GibbsConventionalCFCMC},
    {"GIBBS_CONVENTIONAL_CBCFCMC", Move::Types::GibbsConventionalCBCFCMC},
    {"GIBBS_SWAP_CFCMC", Move::Types::GibbsSwapCFCMC},
    {"GIBBS_SWAP_CBCFCMC", Move::Types::GibbsSwapCBCFCMC},
    {"GIBBS_IDENTITY_CHANGE_CBMC", Move::Types::GibbsIdentityChangeCBMC},
    {"WIDOM", Move::Types::Widom},
    {"WIDOM_CFCMC", Move::Types::WidomCFCMC},
    {"WIDOM_CBCFCMC", Move::Types::WidomCBCFCMC},
    {"PARALLEL_TEMPERING", Move::Types::ParallelTempering},
    {"HYBRID_MC", Move::Types::HybridMC},
    {"REACTION_CBMC", Move::Types::ReactionCBMC},
    {"REACTION_CONVENTIONAL_CFCMC", Move::Types::ReactionConventionalCFCMC},
    {"REACTION_CONVENTIONAL_CBCFCMC", Move::Types::ReactionConventionalCBCFCMC},
    {"REACTION_CFCMC", Move::Types::ReactionCFCMC},
    {"REACTION_CBCFCMC", Move::Types::ReactionCBCFCMC},
    {"PAIR_SWAP", Move::Types::PairSwap},
    {"PAIR_SWAP_CBMC", Move::Types::PairSwapCBMC},
    {"PAIR_SWAP_CFCMC", Move::Types::PairSwapCFCMC},
    {"PAIR_SWAP_CBCFCMC", Move::Types::PairSwapCBCFCMC},
    {"GROUP_SWAP", Move::Types::GroupSwap},
    {"GROUP_SWAP_CBMC", Move::Types::GroupSwapCBMC},
    {"GROUP_SWAP_CFCMC", Move::Types::GroupSwapCFCMC},
    {"GROUP_SWAP_CBCFCMC", Move::Types::GroupSwapCBCFCMC},
    {"TETHERED_PROTON_HOP", Move::Types::TetheredProtonHop},
    {"PIVOT", Move::Types::Pivot},
    {"CRANKSHAFT", Move::Types::Crankshaft},
    {"REPTATION", Move::Types::Reptation},
    {"CONCERTED_ROTATION", Move::Types::ConcertedRotation},
    {"BEAD_DISPLACEMENT", Move::Types::BeadDisplacement},
    {"BEAD_FLIP", Move::Types::BeadFlip},
    {"DOUBLE_BRIDGING", Move::Types::DoubleBridging},
    {"INTRAMOLECULAR_DOUBLE_REBRIDGING", Move::Types::IntramolecularDoubleRebridging},
    {"CROSS_LINK_SWAP", Move::Types::CrossLinkSwap},
    {"CROSS_LINK_FORMATION_SCISSION", Move::Types::CrossLinkFormationScission},
    {"CROSS_LINK_EXCHANGE", Move::Types::CrossLinkExchange},
    {"PIVOT_CBMC", Move::Types::PivotCBMC},
    {"SWAP_MULTI_TRIAL_CBMC", Move::Types::SwapMultiTrialCBMC},
    {"REINSERTION_MULTI_TRIAL_CBMC", Move::Types::ReinsertionMultiTrialCBMC},
    {"GIBBS_SWAP_MULTI_TRIAL_CBMC", Move::Types::GibbsSwapMultiTrialCBMC},
    {"FRACTIONAL_REINSERTION_CBMC", Move::Types::FractionalReinsertionCBMC},
    {"FRACTIONAL_IDENTITY_EXCHANGE", Move::Types::FractionalIdentityExchange},
};

// two probabilities had a shorter keyword before every move had one
const std::vector<std::pair<const char*, Move::Types>> moveProbabilityAliases = {
    {"identity_change_probability", Move::Types::IdentityChangeCBMC},
    {"gibbs_volume_change_probability", Move::Types::GibbsVolume},
};

std::string moveProbabilityKeyword(const char* moveName)
{
  std::string keyword(moveName);
  std::ranges::transform(keyword, keyword.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return keyword + "_probability";
}

Move::Types moveTypeOfProbabilityKeyword(const std::string& keyword)
{
  for (const auto& [moveName, moveType] : moveTypeNames)
  {
    if (keyword == moveProbabilityKeyword(moveName)) return moveType;
  }
  for (const auto& [alias, moveType] : moveProbabilityAliases)
  {
    if (keyword == alias) return moveType;
  }
  throw nanobind::type_error(
      std::format("MCMoveProbabilities: unknown keyword '{}'; a probability is the name of a move of Move.Types in "
                  "lower case with '_probability' appended, like 'translation_probability'",
                  keyword)
          .c_str());
}

// a temperature a result is converted with: 1 / (k_B T) of zero or a negative number is no inverse temperature
double checkedTemperature(double temperature)
{
  if (!isFiniteValue(temperature) || !(temperature > 0.0))
  {
    throw std::invalid_argument("temperature must be positive and finite");
  }
  return temperature;
}

// (a probability that is not a finite number is read off its bits: the comparison alone took an infinity, which
// made every normalized probability of the table not a number, and with -ffast-math it says nothing of a NaN)
void setMoveProbability(MCMoveProbabilities& probabilities, Move::Types move, double probability)
{
  if (!isFiniteValue(probability) || !(probability >= 0.0))
  {
    throw std::invalid_argument("MCMoveProbabilities: a probability must be finite and can not be negative");
  }
  probabilities.setProbability(move, probability);
}

// the signature shown for the constructor of MCMoveProbabilities: one keyword for every move
std::string moveProbabilitiesSignature()
{
  std::string signature = "def __init__(self, *";
  for (const auto& [moveName, moveType] : moveTypeNames)
  {
    signature += std::format(", {}: float = 0.0", moveProbabilityKeyword(moveName));
  }
  return signature + ") -> None";
}

// a property of a class that is a fraction, and one that is a count of at least one
template <typename Class>
void defineFraction(nanobind::class_<Class>& bound, const char* name, double Class::* member, const char* doc)
{
  bound.def_prop_rw(
      name, [member](const Class& object) { return object.*member; },
      [member, name](Class& object, double value)
      {
        // (finite first, read off the bits: with -ffast-math the comparisons say nothing of a NaN)
        if (!isFiniteValue(value) || !(value >= 0.0 && value <= 1.0))
          throw std::invalid_argument(std::format("{} must be in [0, 1]", name));
        object.*member = value;
      },
      doc);
}

template <typename Class>
void defineCount(nanobind::class_<Class>& bound, const char* name, std::size_t Class::* member, const char* doc)
{
  bound.def_prop_rw(
      name, [member](const Class& object) { return object.*member; },
      [member, name](Class& object, std::size_t value)
      {
        if (value == 0) throw std::invalid_argument(std::format("{} must be at least 1", name));
        object.*member = value;
      },
      doc);
}

// The parameters of every type of a bonded potential, as the potential itself prints them (with their units): a
// term of each type is constructed and its description is kept without the atoms and the values.
template <typename Potential, typename Type, typename NumberOfParameters>
std::string describeParameters(const std::vector<std::pair<const char*, Type>>& types,
                               const NumberOfParameters& numberOfParameters)
{
  using Identifiers = decltype(Potential::identifiers);
  Identifiers identifiers{};
  std::iota(identifiers.begin(), identifiers.end(), std::size_t{0});

  std::string description = "The types and their parameters:\n";
  for (const auto& [name, type] : types)
  {
    const std::size_t count = numberOfParameters[static_cast<std::size_t>(std::to_underlying(type))];
    std::string parameters = count == 0 ? "no parameters" : std::format("{} parameters", count);
    try
    {
      std::string printed = Potential(identifiers, type, std::vector<double>(count, 1.0)).print();
      // "0 - 1 : HARMONIC p_0/k_B=1 [K/A^2], p_1=1 [A]": what follows the name of the type, without the values
      const std::size_t first = printed.find("p_0");
      if (first != std::string::npos)
      {
        printed = printed.substr(first);
        while (!printed.empty() && (printed.back() == '\n' || printed.back() == ' ')) printed.pop_back();
        parameters = std::regex_replace(printed, std::regex("=[-+0-9.eE]+"), "");
      }
    }
    catch (const std::exception&)
    {
    }
    description += std::format("  {}: {}\n", name, parameters);
  }
  return description;
}

// The bonded potentials have one shape: the atoms of the term, a type, and the parameters of that type in the units
// of the molecule files (energies in Kelvin, lengths in Angstrom, angles in degrees). 'numberOfParameters' holds the
// number of parameters of each type, in the order of the enumeration.
template <typename Potential, typename Type, typename NumberOfParameters>
void bindIntraMolecularPotential(nanobind::module_& m, const char* className, const char* typeName,
                                 const std::vector<std::pair<const char*, Type>>& types,
                                 const NumberOfParameters& numberOfParameters)
{
  using Identifiers = decltype(Potential::identifiers);

  // (the documentation of a class is kept by its address)
  static std::deque<std::string> documentation;
  const std::string& parametersOfTypes =
      documentation.emplace_back(describeParameters<Potential, Type>(types, numberOfParameters));

  nanobind::enum_<Type> boundTypes(m, typeName, nanobind::is_arithmetic());
  for (const auto& [name, type] : types) boundTypes.value(name, type);

  const std::string name(className);
  nanobind::class_<Potential>(m, className, parametersOfTypes.c_str())
      .def(
          "__init__",
          [name, numberOfParameters](Potential* potential, Identifiers identifiers, Type type,
                                     std::vector<double> parameters)
          {
            for (std::size_t i = 0; i < identifiers.size(); ++i)
            {
              for (std::size_t j = i + 1; j < identifiers.size(); ++j)
              {
                if (identifiers[i] == identifiers[j])
                {
                  throw std::invalid_argument(std::format("{}: atom {} is named twice", name, identifiers[i]));
                }
              }
            }
            const std::size_t index = static_cast<std::size_t>(std::to_underlying(type));
            if (index >= numberOfParameters.size())
            {
              throw std::invalid_argument(std::format("{}: unknown type", name));
            }
            if (parameters.size() != numberOfParameters[index])
            {
              throw std::invalid_argument(std::format("{}: the type takes {} parameters, {} were given", name,
                                                      numberOfParameters[index], parameters.size()));
            }
            // (read off the bits: a value that is not a finite number went into every energy of the molecule)
            if (!std::ranges::all_of(parameters, [](double parameter) { return isFiniteValue(parameter); }))
            {
              throw std::invalid_argument(std::format("{}: the parameters must be finite", name));
            }
            try
            {
              new (potential) Potential(identifiers, type, parameters);
            }
            catch (const std::runtime_error& error)
            {
              // (a type the potential does not support, for instance)
              throw std::invalid_argument(error.what());
            }
          },
          nanobind::arg("identifiers"), nanobind::arg("type"), nanobind::arg("parameters") = std::vector<double>{})
      .def_ro("identifiers", &Potential::identifiers, "The atoms of the term, as indices into the atoms of the component.")
      .def_ro("type", &Potential::type)
      .def_static(
          "describe_parameters", [&parametersOfTypes]() { return parametersOfTypes; },
          "The parameters of every type, with their units.")
      .def("__repr__", &Potential::print);
}

// The connectivity of a component. Without rigid bodies the bonds are the connections, and a table that is given has
// to be that of the bonds. With rigid bodies the table is given: the connections inside a rigid body have no bond
// potential, since the geometry of the body is fixed. As in a molecule file, every bond, bend and torsion of the
// connectivity that is not inside one rigid body needs a potential; a term that names an atom the component does
// not have is refused.
ConnectivityTable connectivityOfComponent(std::size_t numberOfAtoms, const ConnectivityTable& given,
                                          const Potentials::IntraMolecularPotentials& potentials,
                                          const std::vector<std::vector<std::size_t>>& rigidBodies)
{
  auto checkAtoms = [numberOfAtoms](const char* kind, const auto& terms)
  {
    for (const auto& term : terms)
    {
      for (std::size_t atom : term.identifiers)
      {
        if (atom >= numberOfAtoms)
        {
          throw std::invalid_argument(
              std::format("Component: a {} names atom {}, but the component has {} atoms", kind, atom, numberOfAtoms));
        }
      }
    }
  };
  checkAtoms("bond", potentials.bonds);
  checkAtoms("Urey-Bradley term", potentials.ureyBradleys);
  checkAtoms("bend", potentials.bends);
  checkAtoms("inversion bend", potentials.inversionBends);
  checkAtoms("torsion", potentials.torsions);
  checkAtoms("improper torsion", potentials.improperTorsions);
  checkAtoms("bond-bond term", potentials.bondBonds);
  checkAtoms("bond-bend term", potentials.bondBends);
  checkAtoms("bond-torsion term", potentials.bondTorsions);
  checkAtoms("bend-bend term", potentials.bendBends);
  checkAtoms("bend-torsion term", potentials.bendTorsions);
  checkAtoms("CMAP term", potentials.cmaps);
  checkAtoms("Van der Waals pair", potentials.vanDerWaals);
  checkAtoms("Coulomb pair", potentials.coulombs);
  for (const CMAPPotential& term : potentials.cmaps)
  {
    if (term.mapIndex >= potentials.cmapMaps.size())
    {
      throw std::invalid_argument(std::format("Component: a CMAP term names map {}, but there are {} maps",
                                              term.mapIndex, potentials.cmapMaps.size()));
    }
  }

  // the rigid body an atom is part of, if any (a body of one atom is a flexible atom)
  std::vector<std::optional<std::size_t>> bodyOfAtom(numberOfAtoms);
  try
  {
    FragmentGraph::partitionAtoms(numberOfAtoms, rigidBodies);
  }
  catch (const std::exception& error)
  {
    throw std::invalid_argument(std::format("Component: rigid_bodies: {}", error.what()));
  }
  for (std::size_t body = 0; body < rigidBodies.size(); ++body)
  {
    if (rigidBodies[body].size() < 2) continue;
    for (std::size_t atom : rigidBodies[body]) bodyOfAtom[atom] = body;
  }
  auto insideOneRigidBody = [&](const auto& atoms)
  {
    const std::optional<std::size_t> body = bodyOfAtom[atoms[0]];
    return body.has_value() && std::ranges::all_of(atoms, [&](std::size_t atom) { return bodyOfAtom[atom] == body; });
  };
  auto sameAtoms = [](const auto& a, const auto& b)
  { return std::ranges::equal(a, b) || std::equal(a.begin(), a.end(), b.rbegin(), b.rend()); };

  ConnectivityTable bonds(numberOfAtoms);
  for (const BondPotential& bond : potentials.bonds)
  {
    bonds[bond.identifiers[0], bond.identifiers[1]] = true;
    bonds[bond.identifiers[1], bond.identifiers[0]] = true;
  }

  // (an empty table is one that was not given)
  const bool tableGiven = given.numberOfBeads != 0;
  if (tableGiven && given.numberOfBeads != numberOfAtoms)
  {
    throw std::invalid_argument(std::format("Component: connectivity_table is of {} atoms, the component has {}",
                                            given.numberOfBeads, numberOfAtoms));
  }
  const bool hasRigidBodies = std::ranges::any_of(bodyOfAtom, [](const auto& body) { return body.has_value(); });
  if (!hasRigidBodies)
  {
    if (tableGiven && given.table != bonds.table)
    {
      throw std::invalid_argument(
          "Component: connectivity_table differs from the bonds of intra_molecular_potentials; it can be left out");
    }
  }
  else if (!tableGiven)
  {
    throw std::invalid_argument("Component: with rigid_bodies the connectivity_table is given: the connections inside "
                                "a rigid body have no bond potential to take them from");
  }
  const ConnectivityTable table = hasRigidBodies ? given : bonds;

  for (const std::array<std::size_t, 2>& bond : table.findAllBonds())
  {
    if (insideOneRigidBody(bond)) continue;
    if (!bonds[bond[0], bond[1]])
    {
      throw std::invalid_argument(std::format("Component: the bond {}-{} has no bond potential", bond[0], bond[1]));
    }
  }
  for (const BondPotential& bond : potentials.bonds)
  {
    if (!table[bond.identifiers[0], bond.identifiers[1]])
    {
      throw std::invalid_argument(std::format("Component: the bond potential {}-{} is not a connection of "
                                              "connectivity_table",
                                              bond.identifiers[0], bond.identifiers[1]));
    }
  }
  for (const std::array<std::size_t, 3>& bend : table.findAllBends())
  {
    if (insideOneRigidBody(bend)) continue;
    if (std::ranges::none_of(potentials.bends,
                             [&](const BendPotential& potential) { return sameAtoms(potential.identifiers, bend); }))
    {
      throw std::invalid_argument(
          std::format("Component: the bend {}-{}-{} has no bend potential", bend[0], bend[1], bend[2]));
    }
  }
  for (const std::array<std::size_t, 4>& torsion : table.findAllTorsions())
  {
    if (insideOneRigidBody(torsion)) continue;
    if (std::ranges::none_of(potentials.torsions, [&](const TorsionPotential& potential)
                             { return sameAtoms(potential.identifiers, torsion); }))
    {
      throw std::invalid_argument(std::format("Component: the torsion {}-{}-{}-{} has no torsion potential",
                                              torsion[0], torsion[1], torsion[2], torsion[3]));
    }
  }
  return table;
}

// The types of the bonds, bends and torsions under the names they have in Python (the names of the molecule and
// framework-definition files).
const std::vector<std::pair<const char*, BondType>> bondTypeNames = {{"NONE", BondType::None}, {"FIXED", BondType::Fixed}, {"HARMONIC", BondType::Harmonic}, {"CORE_SHELL_SPRING", BondType::CoreShellSpring}, {"MORSE", BondType::Morse}, {"LJ_12_6", BondType::LJ_12_6}, {"LENNARD_JONES", BondType::LennardJones}, {"BUCKINGHAM", BondType::Buckingham}, {"RESTRAINED_HARMONIC", BondType::RestrainedHarmonic}, {"QUARTIC", BondType::Quartic}, {"CFF_QUARTIC", BondType::CFF_Quartic}, {"MM3", BondType::MM3}};
const std::vector<std::pair<const char*, BendType>> bendTypeNames = {{"RIGID", BendType::Rigid}, {"FIXED", BendType::Fixed}, {"HARMONIC", BendType::Harmonic}, {"CORE_SHELL", BendType::CoreShell}, {"QUARTIC", BendType::Quartic}, {"CFF_QUARTIC", BendType::CFF_Quartic}, {"HARMONIC_COSINE", BendType::HarmonicCosine}, {"COSINE", BendType::Cosine}, {"TAFIPOLSKY", BendType::Tafipolsky}, {"MM3", BendType::MM3}};
const std::vector<std::pair<const char*, TorsionType>> torsionTypeNames = {{"FIXED", TorsionType::Fixed}, {"HARMONIC", TorsionType::Harmonic}, {"HARMONIC_COSINE", TorsionType::HarmonicCosine}, {"THREE_COSINE", TorsionType::ThreeCosine}, {"RYCKAERT_BELLEMANS", TorsionType::RyckaertBellemans}, {"TRAPPE", TorsionType::TraPPE}, {"TRAPPE_EXTENDED", TorsionType::TraPPE_Extended}, {"MOD_TRAPPE", TorsionType::ModifiedTraPPE}, {"CVFF", TorsionType::CVFF}, {"CFF", TorsionType::CFF}, {"CFF2", TorsionType::CFF2}, {"OPLS", TorsionType::OPLS}, {"MM3", TorsionType::MM3}, {"FOURIER_SERIES", TorsionType::FourierSeries}, {"FOURIER_SERIES2", TorsionType::FourierSeries2}, {"CVFF_BLOCKED", TorsionType::CVFFBlocked}, {"POLYNOMIAL", TorsionType::Polynomial}};

template <typename Type>
std::string nameOfType(const std::vector<std::pair<const char*, Type>>& names, Type type)
{
  for (const auto& [name, value] : names)
  {
    if (value == type) return name;
  }
  throw std::invalid_argument("FrameworkDefinition: a potential type that is not available");
}

// What makes a framework flexible: the content of a framework-definition file. The potentials are given per
// combination of pseudo-atom types and apply to every bond, bend and torsion of those types the framework has.
struct FrameworkDefinition
{
  nlohmann::basic_json<nlohmann::raspa_map> data{};
};

// A framework from the content of a CIF file, as the input reader makes it: the cell, the space group and the atoms
// are read with the charges from the requested source; without a number of unit cells the smallest supercell is
// taken in which the cutoffs fit (the minimum-image convention); then the definition is applied.
// (The diagonal positive as well: the rectangular minimum image reads the diagonal alone and rounds with the sign of
// the distance, as for cell vectors along the positive axes. An orthogonal cell turned by 180 degrees about an axis,
// diag(-L, -L, L), has no off-diagonal element and a positive volume, and its images were not folded at all: a
// distance of 6 in a box of 10 stayed 6. Such a cell is TRICLINIC, as 'SimulationBox(cell)' makes it.)
bool cellIsDiagonal(const double3x3& cell)
{
  return cell.ay == 0.0 && cell.az == 0.0 && cell.bx == 0.0 && cell.bz == 0.0 && cell.cx == 0.0 && cell.cy == 0.0 &&
         cell.ax > 0.0 && cell.by > 0.0 && cell.cz > 0.0;
}

// A box from lengths and angles (degrees) that make a cell: finite and positive lengths, angles that close a
// parallelepiped (the cell matrix had a NaN in it otherwise, or no volume), and right angles for a box that is
// called RECTANGULAR (it reads the diagonal of its cell alone).
SimulationBox checkedBox(double a, double b, double c, double alpha, double beta, double gamma,
                         std::optional<SimulationBox::Type> type)
{
  for (double length : {a, b, c})
  {
    if (!isFiniteValue(length) || !(length > 0.0))
      throw std::invalid_argument("SimulationBox: the lengths must be positive and finite (a box without volume)");
  }
  for (double angle : {alpha, beta, gamma})
  {
    if (!isFiniteValue(angle) || !(angle > 0.0) || !(angle < 180.0))
      throw std::invalid_argument("SimulationBox: the angles must lie between 0 and 180 degrees");
  }
  const double ca = std::cos(alpha * Units::DegreesToRadians);
  const double cb = std::cos(beta * Units::DegreesToRadians);
  const double cg = std::cos(gamma * Units::DegreesToRadians);
  if (!(1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg > 1.0e-12))
    throw std::invalid_argument("SimulationBox: the angles do not make a cell (no volume)");
  if (type == SimulationBox::Type::Rectangular && (alpha != 90.0 || beta != 90.0 || gamma != 90.0))
    throw std::invalid_argument("SimulationBox: a cell with angles other than 90 degrees is not RECTANGULAR");
  if (type.has_value())
  {
    return SimulationBox(a, b, c, alpha * Units::DegreesToRadians, beta * Units::DegreesToRadians,
                         gamma * Units::DegreesToRadians, type.value());
  }
  return SimulationBox(a, b, c, alpha * Units::DegreesToRadians, beta * Units::DegreesToRadians,
                       gamma * Units::DegreesToRadians);
}

// The atoms of a term are distinct: a pair of an atom with itself is evaluated at r = 0.
template <std::size_t N>
void requireDistinctAtoms(const std::array<std::size_t, N>& identifiers, std::string_view name)
{
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = i + 1; j < N; ++j)
      if (identifiers[i] == identifiers[j])
        throw std::invalid_argument(std::format("{}: atom {} is named twice", name, identifiers[i]));
}

CIFReader::UseChargesFrom resolvePythonUseChargesFrom(CIFReader::UseChargesFrom useChargesFrom,
                                                      const std::optional<std::string>& pacmanChargeType)
{
  if (!pacmanChargeType.has_value()) return useChargesFrom;
  const auto parsed = CIFReader::pacmanModelFromString(*pacmanChargeType);
  if (!parsed.has_value())
  {
    throw std::invalid_argument(std::format(
        "Framework: unknown pacman_charge_type '{}'; expected 'DDEC6', 'Bader', 'CM5' or 'REPEAT'", *pacmanChargeType));
  }
  if (!CIFReader::isPACMAN(useChargesFrom))
  {
    throw std::invalid_argument("Framework: pacman_charge_type requires use_charges_from to select PACMAN");
  }
  if (useChargesFrom != CIFReader::UseChargesFrom::PACMAN && useChargesFrom != *parsed)
  {
    throw std::invalid_argument(std::format("Framework: conflicting use_charges_from ('{}') and pacman_charge_type ('{}')",
                                            CIFReader::useChargesFromName(useChargesFrom), *pacmanChargeType));
  }
  return *parsed;
}

Framework frameworkFromCIF(const ForceField& forceField, const std::string& content, const std::string& name,
                           std::optional<int3> numberOfUnitCells, CIFReader::UseChargesFrom useChargesFrom,
                           const std::optional<FrameworkDefinition>& definition,
                           const std::optional<std::string>& definitionFile)
{
  if (definition.has_value() && definitionFile.has_value())
  {
    throw std::invalid_argument("Framework: give either a definition or a definition_file, not both");
  }
  try
  {
    const auto cif = CIFReader::readCIFString(content, forceField, useChargesFrom);
    if (!cif.has_value())
    {
      // (a site with an occupancy below one is said as that: it was "could not be read as a CIF file")
      throw std::invalid_argument(
          cif.error() == CIFReader::ParseError::invalidForceField
              ? std::format("Framework: '{}' has atoms the force field has no pseudo-atom for", name)
              : cif.error() == CIFReader::ParseError::partialOccupancy
                    ? std::format("Framework: '{}' has sites with a partial occupancy: a disordered model, which "
                                  "names no one structure",
                                  name)
                    : std::format("Framework: '{}' could not be read as a CIF file", name));
    }
    const auto& [simulationBox, spaceGroupHallNumber, definedAtoms, fractionalAtomsUnitCell] = cif.value();
    if (definedAtoms.empty())
    {
      throw std::invalid_argument(std::format("Framework: no atoms were read from '{}' as a CIF file", name));
    }

    int3 cells{};
    if (numberOfUnitCells.has_value())
    {
      cells = *numberOfUnitCells;
      if (cells.x < 1 || cells.y < 1 || cells.z < 1)
      {
        throw std::invalid_argument("Framework: number_of_unit_cells must be at least 1 in every direction");
      }
    }
    else
    {
      const double cutOff =
          std::max({forceField.cutOffFrameworkVDWAutomatic ? 0.0 : forceField.cutOffFrameworkVDW,
                      forceField.cutOffMoleculeVDWAutomatic ? 0.0 : forceField.cutOffMoleculeVDW,
                      forceField.useCharge && !forceField.cutOffCoulombAutomatic ? forceField.cutOffCoulomb : 0.0});
      cells = simulationBox.smallestNumberOfUnitCellsForMinimumImagesConvention(cutOff);
      cells.x = std::max(cells.x, std::int32_t{1});
      cells.y = std::max(cells.y, std::int32_t{1});
      cells.z = std::max(cells.z, std::int32_t{1});
    }

    Framework framework(forceField, name, simulationBox, spaceGroupHallNumber, definedAtoms, fractionalAtomsUnitCell,
                        cells);
    if (definition.has_value()) framework.applyFrameworkDefinition(forceField, definition->data);
    if (definitionFile.has_value()) framework.readFrameworkDefinition(forceField, *definitionFile);
    return framework;
  }
  catch (const std::runtime_error& error)
  {
    throw std::invalid_argument(std::format("Framework: {}", error.what()));
  }
}

// What a molecule file says of a flexible molecule besides its potentials: the chiral centres, the fixed atoms of the
// partial reinsertions, the repeat units of a chain, and the two atoms of the end-to-end distance. These are read
// and checked by the reader of the molecule files itself, from a description with the keys of such a file.
void describeFlexibleComponent(Component& component, const std::vector<std::array<std::size_t, 4>>& chiralCenters,
                               const std::vector<std::vector<std::size_t>>& partialReinsertionFixedAtoms,
                               const std::vector<std::vector<std::size_t>>& repeatUnits,
                               const std::optional<std::array<std::size_t, 2>>& endToEndAtoms)
{
  if (component.rigid)
  {
    if (!chiralCenters.empty() || !partialReinsertionFixedAtoms.empty() || !repeatUnits.empty() ||
        endToEndAtoms.has_value())
    {
      throw std::invalid_argument("Component: chiral_centers, partial_reinsertion_fixed_atoms, repeat_units and "
                                  "end_to_end_atoms are of a flexible molecule; this one is a single rigid body");
    }
    return;
  }

  using Description = nlohmann::basic_json<nlohmann::raspa_map>;
  Description description = Description::object();
  if (!chiralCenters.empty()) description["ChiralCenters"] = chiralCenters;
  if (!partialReinsertionFixedAtoms.empty()) description["Partial-reinsertion"] = partialReinsertionFixedAtoms;
  if (!repeatUnits.empty()) description["RepeatUnits"] = repeatUnits;
  if (endToEndAtoms.has_value()) description["EndToEndAtoms"] = *endToEndAtoms;

  try
  {
    component.intraMolecularPotentials.chiralCenters = component.readChiralCenters(description);
    component.partialReinsertionFixedAtoms = component.readPartialReinsertionFixedAtoms(description);
    component.repeatUnits = component.readRepeatUnits(description);
    component.endToEndAtoms = component.determineEndToEndAtoms(description);
    // whether the part that is not fixed can be grown is found when its growth plan is made
    for (const std::vector<std::size_t>& fixedAtoms : component.partialReinsertionFixedAtoms)
    {
      component.growthPlan(fixedAtoms);
    }
  }
  catch (const std::runtime_error& error)
  {
    throw std::invalid_argument(std::format("Component: {}", error.what()));
  }
}

// A reaction that has not been given a move takes the one reaction move of its system that has a probability.
const Move::Types reactionMoveNotGiven = Move::Types::Count;

// Gives a system its reactions, as the input reader does for 'Reactions': a reaction is driven by one reaction move,
// the one it names or the only one of the system that has a probability; its stoichiometry has an entry for every
// component; and the reactions of the fractional-molecule moves have their fractional molecules made.
void setReactions(System& system, std::vector<Reaction> reactions)
{
  if (reactions.empty()) return;

  const std::array reactionMoves{Move::Types::ReactionCBMC, Move::Types::ReactionCFCMC, Move::Types::ReactionCBCFCMC,
                                 Move::Types::ReactionConventionalCFCMC, Move::Types::ReactionConventionalCBCFCMC};
  std::vector<Move::Types> enabled;
  for (const Move::Types move : reactionMoves)
  {
    if (system.mc_moves_probabilities.getProbability(move) > 0.0) enabled.push_back(move);
  }
  if (enabled.empty())
  {
    throw std::invalid_argument("System: reactions are given, but no reaction move has a probability in "
                                "system_probabilities (reaction_cbmc_probability, for instance)");
  }

  const std::size_t numberOfComponents = system.components.size();
  for (std::size_t id = 0; id < reactions.size(); ++id)
  {
    Reaction& reaction = reactions[id];
    reaction.id = id;
    if (reaction.reactantStoichiometry.size() != numberOfComponents ||
        reaction.productStoichiometry.size() != numberOfComponents)
    {
      throw std::invalid_argument(std::format("System: reaction {} has {} reactants and {} products; both lists have "
                                              "an entry for each of the {} components",
                                              id, reaction.reactantStoichiometry.size(),
                                              reaction.productStoichiometry.size(), numberOfComponents));
    }
    if (reaction.reactionMove == reactionMoveNotGiven)
    {
      if (enabled.size() > 1)
      {
        throw std::invalid_argument(std::format("System: several reaction moves have a probability; reaction {} has "
                                                "to name the move that drives it",
                                                id));
      }
      reaction.reactionMove = enabled.front();
    }
    else if (!std::ranges::contains(enabled, reaction.reactionMove))
    {
      throw std::invalid_argument(std::format("System: the move of reaction {} has no probability in "
                                              "system_probabilities",
                                              id));
    }
  }

  // A lambda coordinate that is followed takes a dU/dlambda group: those of the components and those of the reactions.
  // Of the components only the histograms that drive a fractional molecule take one, the ones the system gave a
  // group to ('System::assignDUdlambdaGroups'). Every histogram that asks for dU/dlambda used to be counted: a
  // component with 'thermodynamic_integration' but without a fractional-molecule move took a group here that the
  // system never hands out, and a set of reactions that fits was refused.
  std::size_t numberOfDUDlambda{0};
  for (const Component& component : system.components)
  {
    for (const PropertyLambdaProbabilityHistogram* histogram :
         {&component.lambdaGC, &component.lambdaGibbs, &component.lambdaPairSwap, &component.lambdaPairSwapCB,
          &component.lambdaGroupSwap, &component.lambdaGroupSwapCB})
    {
      if (histogram->computeDUdlambda && histogram->dUdlambdaGroupId != 0) ++numberOfDUDlambda;
    }
  }
  for (const Reaction& reaction : reactions)
  {
    if (reaction.isSerialRxCFC()) numberOfDUDlambda += 1;
    if (reaction.isParallelRxCFC()) numberOfDUDlambda += 2;
  }
  if (numberOfDUDlambda > maximumNumberOfDUDlambdaGroups)
  {
    throw std::invalid_argument(std::format("System: {} lambda coordinates are asked for, at most {} can be followed "
                                            "at the same time",
                                            numberOfDUDlambda, maximumNumberOfDUDlambdaGroups));
  }

  system.reactions.list = std::move(reactions);
  if (system.usesReactionConventionalCFCMC()) system.createReactionFractionalMolecules();
}

// The component of an analysis of molecules: one the system has and that asked for the analysis.
template <typename Property>
void checkSampledComponent(const Property& property, std::size_t component, const char* name)
{
  if (component >= property.numberOfComponents || !property.isSampled(component))
  {
    throw nanobind::index_error(std::format("{}: component {} is not sampled", name, component).c_str());
  }
}

// A system builds its own property from the settings of the one it is given ('set_property_msd' and the like), sized
// for its molecules, components and blocks: the object of the caller is not the one that samples. To let that object
// hold the results nevertheless, the binding remembers which Python object was given to which Python system, and
// assigns the property of the system to it when it is set and whenever a system is copied out of a driver. The
// references are kept here, in a table of the module with the systems as weak keys; the systems themselves know
// nothing of them.
nanobind::handle givenPropertiesTable;

using CopyOfGivenProperty = void (*)(const System&, nanobind::handle);
std::vector<std::pair<const char*, CopyOfGivenProperty>> copiesOfGivenProperties;

template <auto member>
using PropertyOfMember = typename std::remove_cvref_t<decltype(std::declval<System&>().*member)>::value_type;

template <auto member>
void copyPropertyTo(const System& system, nanobind::handle given)
{
  if ((system.*member).has_value()) nanobind::cast<PropertyOfMember<member>&>(given) = *(system.*member);
}

// The properties given to a system, by the name of their setter; none when nothing was given.
nanobind::object givenPropertiesOf(nanobind::handle system) { return givenPropertiesTable.attr("get")(system); }

// Remembers the object given to the setter 'name' of a system (or forgets it, for None), and brings it up to date.
template <auto member>
void attachGivenProperty(nanobind::handle system, const char* name, nanobind::handle property)
{
  nanobind::object given = givenPropertiesOf(system);
  if (property.is_none())
  {
    if (!given.is_none()) given.attr("pop")(name, nanobind::none());
    return;
  }
  if (given.is_none())
  {
    given = nanobind::dict();
    givenPropertiesTable.attr("__setitem__")(system, given);
  }
  given.attr("__setitem__")(name, property);
  copyPropertyTo<member>(nanobind::cast<const System&>(system), property);
}

template <auto member>
std::optional<PropertyOfMember<member>> givenPropertyOrNone(nanobind::handle property, const char* name)
{
  using Property = PropertyOfMember<member>;
  if (property.is_none()) return std::nullopt;
  if (!nanobind::isinstance<Property>(property))
  {
    throw nanobind::type_error(std::format("{}: the property is of another type", name).c_str());
  }
  return nanobind::cast<const Property&>(property);
}

// Binds a setter of a property of the system that remembers the object it is given.
template <auto member, typename Setter>
void bindGivenProperty(nanobind::class_<System>& system, const char* name, Setter setter)
{
  copiesOfGivenProperties.emplace_back(name, &copyPropertyTo<member>);
  system.def(
      name,
      [name, setter](nanobind::handle self, nanobind::handle property)
      {
        std::invoke(setter, nanobind::cast<System&>(self), givenPropertyOrNone<member>(property, name));
        attachGivenProperty<member>(self, name, property);
      },
      nanobind::arg("property") = nanobind::none());
}

// A driver works on its own copy of the systems it is given: the kits are value-based and keep no references to the
// objects of the caller. To let those objects hold the results nevertheless, the systems of the driver are assigned
// back to the Python objects they were copied from whenever a phase returns (copy in, copy out), and their properties
// to the objects that were given to the setters of those systems. Inside a call-back the phase has not returned yet,
// and the systems of the driver itself ('systems') are the ones to read.
template <typename Driver>
struct DriverOfGivenSystems : Driver
{
  using Driver::Driver;

  std::vector<nanobind::object> givenSystems;

  // Whether 'setup' (or 'run', or a restart) has prepared the driver. Without output files the stages had no
  // way to tell: they ran with ideal-gas weights of one, no Ewald or grid initialization and none of the checks.
  bool prepared{false};
  void requirePrepared(const char* stage) const
  {
    if (!prepared)
    {
      throw std::runtime_error(std::format("'{}' needs a driver that was set up: call 'setup' first (or 'run', "
                                           "which runs every stage)", stage));
    }
  }

  void copyOut()
  {
    if (givenSystems.size() != this->systems.size()) return;

    // an object that was given more than once, a system to the driver or a property to its systems, has no single
    // one to take and is left as it was
    auto once = [](const std::vector<nanobind::object>& objects, nanobind::handle object)
    { return std::ranges::count_if(objects, [&](const nanobind::object& item) { return item.is(object); }) == 1; };

    std::vector<nanobind::object> givenProperties;
    for (std::size_t i = 0; i < givenSystems.size(); ++i)
    {
      if (std::ranges::find_if(givenSystems.begin(), givenSystems.begin() + static_cast<std::ptrdiff_t>(i),
                               [&](const nanobind::object& item) { return item.is(givenSystems[i]); }) !=
          givenSystems.begin() + static_cast<std::ptrdiff_t>(i))
      {
        continue;
      }
      nanobind::object given = givenPropertiesOf(givenSystems[i]);
      if (given.is_none()) continue;
      for (nanobind::handle property : given.attr("values")()) givenProperties.push_back(nanobind::borrow(property));
    }

    for (std::size_t i = 0; i < givenSystems.size(); ++i)
    {
      if (!once(givenSystems, givenSystems[i])) continue;
      nanobind::cast<System&>(givenSystems[i]) = this->systems[i];

      nanobind::object given = givenPropertiesOf(givenSystems[i]);
      if (given.is_none()) continue;
      for (const auto& [name, copy] : copiesOfGivenProperties)
      {
        nanobind::object property = given.attr("get")(name);
        if (!property.is_none() && once(givenProperties, property)) copy(this->systems[i], property);
      }
    }
  }
};

// The constructors of an evolution of one value per cycle: over the cycles given (those of all phases, by either
// keyword), or over those of the driver when none are given.
template <typename Property>
void bindEvolutionConstructors(nanobind::class_<Property>& evolution)
{
  auto construct =
      [](Property* property, std::size_t number_of_cycles, std::size_t sample_every,
         std::optional<std::size_t> write_every)
  {
    if (sample_every == 0) throw std::invalid_argument("sample_every must be positive");
    new (property) Property(number_of_cycles, sample_every, write_every);
  };
  // 'number_of_cycles' is the keyword of the 3.1.0 release
  for (const char* cycles : {"number_of_production_cycles", "number_of_cycles"})
  {
    evolution.def("__init__", construct, nanobind::arg(cycles), nanobind::arg("sample_every") = 1,
                  nanobind::arg("write_every") = nanobind::none());
  }
  evolution
      .def(
          "__init__",
          [construct](Property* property, std::size_t sample_every, std::optional<std::size_t> write_every)
          { construct(property, 0, sample_every, write_every); },
          nanobind::arg("sample_every") = 1, nanobind::arg("write_every") = nanobind::none())
      .def_ro("sample_every", &Property::sampleEvery)
      .def_ro("write_every", &Property::writeEvery);
}

// What only the driver knows is filled in on its copy of a system: the cycles an evolution is recorded over (all
// phases, as the input reader sizes them) when the property was made without them, and the index of the system in
// the names of the LAMMPS files.
const std::size_t systemIdNotGiven = std::numeric_limits<std::size_t>::max();

void completeProperties(System& system, std::size_t systemId, std::size_t numberOfCycles)
{
  if (auto& property = system.propertyNumberOfMoleculesEvolution; property.has_value() && property->totalSamples == 0)
  {
    property = PropertyNumberOfMoleculesEvolution(numberOfCycles, system.components.size(), property->sampleEvery,
                                                  property->writeEvery);
  }
  if (auto& property = system.propertyVolumeEvolution; property.has_value() && property->totalSamples == 0)
  {
    property = PropertyVolumeEvolution(numberOfCycles, property->sampleEvery, property->writeEvery);
  }
  if (auto& property = system.propertyConservedEnergyEvolution; property.has_value() && property->totalSamples == 0)
  {
    property = PropertyConservedEnergyEvolution(numberOfCycles, property->sampleEvery, property->writeEvery);
  }
  if (auto& writer = system.writeLammpsData; writer.has_value() && writer->systemId == systemIdNotGiven)
  {
    writer = WriteLammpsData(systemId, writer->sampleEvery);
  }
}

// The reservoir of a system as its components are at this moment. The mole fractions are normalized and the
// equation of state is computed when a system is constructed, and neither was done again when a component, a live
// object, was changed afterwards: a mole fraction set on it was used as it is (not normalized, next to the fugacity
// coefficients and excess molecules of the old composition), and a fugacity coefficient set to None stayed None,
// which the swap moves take for one, an ideal gas, where the equation of state was asked for. For the system that a
// driver takes both are done again when they are out of date: a component that is exchanged with the reservoir has
// no coefficient, or its fluid was not computed since its mole fraction was set ('mol_fraction' takes the old one
// away), or the mole fractions do not add up to one. The coefficients of a mixture depend on all of its mole
// fractions, so all of them are computed, with the Peng-Robinson equation as the constructor and the pressure of the
// system do it, except those that were given. A reservoir that is up to date is left as it is: its coefficients may
// be those of another equation, which 'EquationOfState' computed for the components of the system.
void renewReservoir(System& system)
{
  std::vector<double> fractions;
  for (const Component& component : system.components) fractions.push_back(component.molFraction);
  system.rescaleMolarFractions();

  // (fractions that were normalized before add up to one to the rounding of each term and of the sum)
  const double rounding = static_cast<double>(fractions.size() + 1) * std::numeric_limits<double>::epsilon();
  bool upToDate = true;
  for (std::size_t i = 0; i < fractions.size(); ++i)
  {
    const Component& component = system.components[i];
    if (!component.swappable) continue;
    if (!component.fugacityCoefficient.has_value() || !(component.compressibility > 0.0) ||
        std::abs(component.molFraction - fractions[i]) > rounding * component.molFraction)
    {
      upToDate = false;
    }
  }
  if (upToDate)
  {
    for (std::size_t i = 0; i < fractions.size(); ++i) system.components[i].molFraction = fractions[i];
    return;
  }

  for (Component& component : system.components)
  {
    if (!component.fugacityCoefficientGiven) component.fugacityCoefficient = std::nullopt;
  }
  system.equationOfState =
      EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals,
                      system.temperature, system.input_pressure, system.simulationBox, system.heliumVoidFraction,
                      system.components);
  // The excess molecules are now those of the box as it is, and scale with the volume from there, as the
  // constructor sets it for the box it has: a system that comes back from a run that changed its volume would
  // otherwise have them scaled from the volume of its first box.
  system.averageLoadings.excessReferenceVolume = system.simulationBox.volume;
}

template <typename Driver>
void bindDriver(nanobind::module_& m, const char* name)
{
  using Bound = DriverOfGivenSystems<Driver>;
  using CallBack = std::function<void()>;

  auto construct =
      [](Bound* driver, std::size_t number_of_production_cycles, std::size_t number_of_pre_initialization_cycles,
         std::size_t number_of_initialization_cycles, std::size_t number_of_equilibration_cycles,
         std::size_t print_every, std::size_t write_binary_restart_every, std::size_t rescale_wang_landau_every,
         std::size_t optimize_mc_moves_every, nanobind::typed<nanobind::sequence, System> systems,
         std::optional<std::size_t> random_seed, std::optional<std::size_t> blocks_given, bool output_to_files)
  {
    std::vector<nanobind::object> given;
    for (nanobind::handle item : systems)
    {
      if (!nanobind::isinstance<System>(item)) throw nanobind::type_error("systems: a sequence of System is expected");
      given.push_back(nanobind::borrow(item));
    }

    // The driver has one number of blocks. Given here, its copies of the systems are sized for it; otherwise it
    // is that of the systems, which then have to agree.
    if (blocks_given == 0uz) throw std::invalid_argument("number_of_blocks must be positive");
    std::size_t number_of_blocks = blocks_given.value_or(5);
    if (!blocks_given.has_value() && !given.empty())
    {
      number_of_blocks = nanobind::cast<const System&>(given.front()).numberOfBlocks();
      for (const nanobind::object& item : given)
      {
        if (nanobind::cast<const System&>(item).numberOfBlocks() != number_of_blocks)
        {
          throw std::invalid_argument("the systems differ in their number of blocks: give 'number_of_blocks' to "
                                      "the driver");
        }
      }
    }

    std::vector<System> copies;
    for (const nanobind::object& item : given)
    {
      copies.push_back(nanobind::cast<const System&>(item));
      // (the components of a system are live objects: a move switched on through them after the system was built
      // has no fractional molecule, and addressed one past the atoms)
      if (const std::optional<std::string> reason = copies.back().missingFractionalMoleculeReason())
      {
        throw std::invalid_argument(*reason);
      }
      // (and what the constructor derived from the move tables is not derived again)
      if (const std::optional<std::string> reason = copies.back().staleMoveSetupReason())
      {
        throw std::invalid_argument(*reason);
      }
      // (what it derived from the mole fractions and the fugacity coefficients of the components is, when one of
      // them was changed)
      renewReservoir(copies.back());
      // the partition function of a species named after the system was built, at the temperature of the system
      for (Component& component : copies.back().components)
      {
        component.updateLnPartitionFunction(copies.back().temperature);
      }
      if (!copies.back().hasNumberOfBlocks(number_of_blocks)) copies.back().setNumberOfBlocks(number_of_blocks);

      // The analyses of the molecules that the components ask for (their histograms, shape, backbone statistics and
      // end-to-end autocorrelation function) are created here, as the input reader creates them once the driver is
      // known: the autocorrelation function has its lags in picoseconds for molecular dynamics and in cycles for
      // Monte Carlo.
      System& system = copies.back();
      completeProperties(system, copies.size() - 1,
                         number_of_pre_initialization_cycles + number_of_initialization_cycles +
                             number_of_equilibration_cycles + number_of_production_cycles);
      // as the input reader: the lags of an MSD not yet sampled are in picoseconds for molecular dynamics and in
      // cycles (a time step of zero) for Monte Carlo
      if (system.propertyMSD.has_value() && system.propertyMSD->countMSD == 0uz)
      {
        system.propertyMSD->timeStep = std::same_as<Driver, MolecularDynamics> ? system.timeStep : 0.0;
      }
      // a system that comes back from an earlier driver brings what that driver sampled: made again here, a
      // continuation started its histograms and correlation functions from nothing (the MSD above is kept likewise)
      //
      // Each of the four analyses on its own ('System::completeMoleculeProperties'). They were taken together: with
      // one of them sampled by an earlier driver none was created, so that an analysis asked for between two
      // drivers, or for another component, stayed None and was not sampled. And an autocorrelation function that
      // came from a Monte Carlo driver kept its lags in cycles under molecular dynamics. Settings that were changed
      // between two drivers are taken up, and an analysis that no component asks for any more is dropped.
      try
      {
        system.completeMoleculeProperties(number_of_blocks, std::same_as<Driver, MolecularDynamics>);
      }
      catch (const std::runtime_error& error)
      {
        throw std::invalid_argument(error.what());
      }
    }
    new (driver) Bound(
        SimulationSchedule{number_of_production_cycles, number_of_pre_initialization_cycles,
                           number_of_initialization_cycles, number_of_equilibration_cycles, print_every,
                           write_binary_restart_every, rescale_wang_landau_every, optimize_mc_moves_every},
        copies, random_seed, number_of_blocks, output_to_files);
    driver->givenSystems = std::move(given);
  };

  nanobind::class_<Bound> driver(m, name);

  // the production cycles also go by the keyword 'number_of_cycles' of the 3.1.0 release
  for (const char* cycles : {"number_of_production_cycles", "number_of_cycles"})
  {
    driver.def("__init__", construct, nanobind::arg(cycles), nanobind::arg("number_of_pre_initialization_cycles") = 0,
               nanobind::arg("number_of_initialization_cycles") = 0,
               nanobind::arg("number_of_equilibration_cycles") = 0, nanobind::arg("print_every") = 5000,
               nanobind::arg("write_binary_restart_every") = 5000, nanobind::arg("rescale_wang_landau_every") = 1000,
               nanobind::arg("optimize_mc_moves_every") = 100, nanobind::arg("systems") = nanobind::list(),
               nanobind::arg("random_seed") = nanobind::none(), nanobind::arg("number_of_blocks") = nanobind::none(),
               nanobind::arg("output_to_files") = false);
  }

  // The systems of the driver itself are live objects as well ('systems'): what was changed on their components since
  // the driver was made, before a phase, between two cycles or in a call-back, is taken up as it is for the systems that
  // it is given, and refused where that is refused. (Only the reservoir was made again: a move switched on by then ran
  // without its fractional molecule, and a change of the ideal-gas partition function was not taken up.)
  const auto renewSystems = [](Bound& d)
  {
    for (System& system : d.systems)
    {
      if (const std::optional<std::string> reason = system.missingFractionalMoleculeReason())
        throw std::invalid_argument(*reason);
      if (const std::optional<std::string> reason = system.staleMoveSetupReason())
        throw std::invalid_argument(*reason);
      // (the blocks of the statistics are those of the driver, whose samples are filed by them: statistics of another
      // number were written past their end. The systems of a driver can not be given another number.)
      if (!system.hasNumberOfBlocks(d.estimation.numberOfBins))
      {
        throw std::invalid_argument(std::format("the statistics of a system of the driver no longer have the {} blocks "
                                                "of the driver",
                                                d.estimation.numberOfBins));
      }
      renewReservoir(system);
      for (Component& component : system.components) component.updateLnPartitionFunction(system.temperature);
    }
  };

  auto step = [&driver, renewSystems](const char* pythonName, void (Driver::*function)())
  {
    const bool prepares = std::string_view(pythonName) != "tear_down";
    driver.def(pythonName, [function, prepares, renewSystems](Bound& d)
               {
                 if (prepares) renewSystems(d);
                 (d.*function)();
                 if (prepares) d.prepared = true;
                 d.copyOut();
               });
  };
  auto phase = [&driver, renewSystems](const char* pythonName, void (Driver::*function)(CallBack, std::size_t))
  {
    driver.def(
        pythonName,
        [function, pythonName, renewSystems](Bound& d, std::optional<CallBack> call_back_function,
                                                std::size_t call_back_every)
        {
          d.requirePrepared(pythonName);
          renewSystems(d);
          // None, as the type stubs advertise, is no callback (nanobind refused it for a plain std::function)
          CallBack callBack = [&d, &call_back_function, renewSystems]()
          {
            if (!call_back_function.has_value()) return;
            (*call_back_function)();
            renewSystems(d);
          };
          (d.*function)(std::move(callBack), call_back_every);
          d.copyOut();
        },
        nanobind::arg("call_back_function").none() = nanobind::none(), nanobind::arg("call_back_every") = 100);
  };

  step("run", &Driver::run);
  step("setup", &Driver::setup);
  step("tear_down", &Driver::tearDown);
  phase("pre_initialize", &Driver::preInitialize);
  phase("initialize", &Driver::initialize);
  phase("equilibrate", &Driver::equilibrate);
  phase("production", &Driver::production);

  // continues from a binary restart file, as the command-line program does for 'RestartFromBinaryFile': the driver
  // is read back, and what the file does not hold is made again (the output files and the interpolation grids)
  driver.def(
      "restart_from_binary_file",
      [](Bound& d, const std::string& file_name)
      {
        // the device of the multiple-try grower belongs to the machine, not to the state: it is not in the file
        std::vector<PairDevice> devices;
        for (const System& system : d.systems) devices.push_back(system.cbmcDevice);
        const bool outputToFiles = d.outputToFiles;

        // The reader refills the vectors of systems, components and reactions, which frees the objects a Python
        // reference ('driver.systems[0]', 'system.components[0]') still points at: the restored state is moved
        // into the old objects instead, so that those references stay valid and see it. That needs the counts of
        // the file to be those of the driver (and of the systems it was given, which 'copyOut' assigns to): a file
        // of other counts is refused before the driver is touched, by reading it first into a driver of its own.
        {
          auto probe = std::make_unique<Driver>();
          readBinaryRestartFile(*probe, file_name);
          if (probe->systems.size() != d.systems.size())
          {
            throw std::invalid_argument(std::format("restart_from_binary_file: the file holds {} systems, the driver {}",
                                                    probe->systems.size(), d.systems.size()));
          }
          for (std::size_t i = 0; i < d.systems.size(); ++i)
          {
            if (probe->systems[i].components.size() != d.systems[i].components.size() ||
                probe->systems[i].reactions.list.size() != d.systems[i].reactions.list.size())
            {
              throw std::invalid_argument(
                  std::format("restart_from_binary_file: system {} of the file has {} components and {} reactions, "
                              "that of the driver {} and {}",
                              i, probe->systems[i].components.size(), probe->systems[i].reactions.list.size(),
                              d.systems[i].components.size(), d.systems[i].reactions.list.size()));
            }
          }
        }

        std::vector<System> held = std::move(d.systems);
        try
        {
          readBinaryRestartFile(static_cast<Driver&>(d), file_name);
        }
        catch (...)
        {
          // the objects the references point at stay with the driver
          d.systems = std::move(held);
          throw;
        }
        if (held.size() == d.systems.size())
        {
          for (std::size_t i = 0; i < held.size(); ++i)
          {
            std::vector<Component> components = std::move(held[i].components);
            std::vector<Reaction> reactions = std::move(held[i].reactions.list);
            held[i] = std::move(d.systems[i]);
            if (components.size() == held[i].components.size())
            {
              for (std::size_t k = 0; k < components.size(); ++k) components[k] = std::move(held[i].components[k]);
              held[i].components = std::move(components);
            }
            if (reactions.size() == held[i].reactions.list.size())
            {
              for (std::size_t k = 0; k < reactions.size(); ++k) reactions[k] = std::move(held[i].reactions.list[k]);
              held[i].reactions.list = std::move(reactions);
            }
          }
          d.systems = std::move(held);
        }

        d.outputToFiles = outputToFiles;
        if (devices.size() == d.systems.size())
        {
          for (std::size_t i = 0; i < devices.size(); ++i) d.systems[i].cbmcDevice = devices[i];
        }
        if (d.outputToFiles) d.createOutputFiles();
        d.createInterpolationGrids();
        d.prepared = true;
        d.copyOut();
      },
      nanobind::arg("file_name") = "restart_data.bin",
      "Reads the state of the driver from a binary restart file; 'run' then continues where that run stopped. A "
      "restart file is written every 'write_binary_restart_every' cycles when 'output_to_files' is set.");

  // a single cycle does not copy out: the phases and 'tear_down' do
  if constexpr (requires(Driver d) { d.performCycle(); })
  {
    driver.def("cycle", [renewSystems](Bound& d)
               {
                 d.requirePrepared("cycle");
                 renewSystems(d);
                 d.performCycle();
               });
  }

  driver.def_prop_ro(
      "number_of_blocks", [](const Bound& d) { return d.estimation.numberOfBins; },
      "The number of blocks the averages and their errors are computed over.");

  driver.def_prop_ro("systems",
                     [](nanobind::handle self)
                     {
                       // the live objects, each held by the parent: a copied vector lost every change made through it
                       nanobind::list list;
                       for (System& item : nanobind::cast<Bound&>(self).systems)
                         list.append(nanobind::cast(&item, nanobind::rv_policy::reference_internal, self));
                       return list;
                     });
}

namespace
{
using PythonBond = std::tuple<std::size_t, std::size_t, double>;

std::vector<BondDipoleDefinition> bondDefinitions(const std::vector<PythonBond>& bonds, std::size_t count)
{
  std::vector<BondDipoleDefinition> definitions;
  definitions.reserve(bonds.size());
  for (const auto& [a, b, moment] : bonds)
  {
    if (a == b || a >= count || b >= count)
      throw std::invalid_argument("Bond dipoles require two distinct atom indices in the molecule or unit cell");
    const auto magnitude = BondDipoleDefinition::fromDebye(moment);
    if (!magnitude) throw std::invalid_argument("Bond dipole magnitude and its square must be finite");
    definitions.push_back({a, b, *magnitude});
  }
  return definitions;
}

auto pythonBonds(std::span<const BondDipoleDefinition> bonds)
{
  std::vector<PythonBond> result;
  result.reserve(bonds.size());
  for (const auto& d : bonds) result.emplace_back(d.A, d.B, d.magnitude * Units::DebyeConversionFactor);
  return result;
}

auto pythonSites(std::span<const BondDipoleSite> sites)
{
  std::vector<std::tuple<std::size_t, std::size_t, double3, double3, double>> result;
  result.reserve(sites.size());
  for (const auto& d : sites)
    result.emplace_back(d.a, d.b, d.position, Units::DebyeConversionFactor * d.moment, d.scaling);
  return result;
}

// The move table of a system as Python reads it. The moves of a system are drawn through the tables of its
// components, which the constructor fills from this table, and what the constructor derives from it (the tables
// of the components, the volume that fluctuates or not) is not derived again. Bound as the live member, a
// probability written to it afterwards changed what the table says and not what is drawn: a volume move set to
// zero was still made at its old rate, in a system that reported none. The table is handed out as a copy of this
// type, which reads as any table of move probabilities and refuses to be changed.
struct SystemMoveProbabilities : MCMoveProbabilities
{
  explicit SystemMoveProbabilities(const MCMoveProbabilities& probabilities) : MCMoveProbabilities(probabilities) {}
};

[[noreturn]] void refuseSystemMoveProbability()
{
  throw std::invalid_argument(
      "System.mc_moves_probabilities can not be changed: the moves of a system are joined into the tables of its "
      "components when the system is constructed, and are drawn from those; give the probabilities to the "
      "constructor ('system_probabilities')");
}

// The settings of the statistics of a move that Python can set (its maximum change, the acceptance aimed at and
// the limits of the maximum change), one value for a move and three for a move along x, y and z. A value that is
// not a finite number was taken: the move is made with it, and the optimization of the maximum change compares
// with it.
bool isFiniteSetting(double value) { return isFiniteValue(value); }
bool isFiniteSetting(const double3& value)
{
  return isFiniteValue(value.x) && isFiniteValue(value.y) && isFiniteValue(value.z);
}

template <typename T>
auto moveSetting(T MoveStatistics<T>::* member)
{
  return [member](const MoveStatistics<T>& statistics) { return statistics.*member; };
}

// Every value of the setting (one, or one for x, y and z) passes the test.
template <typename Test>
bool everySetting(double value, Test&& test) { return test(value); }
template <typename Test>
bool everySetting(const double3& value, Test&& test) { return test(value.x) && test(value.y) && test(value.z); }

// The maximum change and its limits are sizes of a step: a negative one was taken, and gave a hybrid Monte Carlo move
// a negative time step.
template <typename T>
void requireMoveStep(const char* name, const T& value)
{
  if (!isFiniteSetting(value) || !everySetting(value, [](double v) { return v >= 0.0; }))
    throw std::invalid_argument(std::format("{} must be finite and not negative", name));
}

template <typename T>
void setMoveLimits(MoveStatistics<T>& statistics, const T& lower, const T& upper)
{
  requireMoveStep("lower_limit", lower);
  requireMoveStep("upper_limit", upper);
  if (!everySetting(upper - lower, [](double v) { return v >= 0.0; }))
  {
    throw std::invalid_argument(
        "lower_limit must not be above upper_limit (set_limits(lower_limit, upper_limit) sets the two together)");
  }
  statistics.lowerLimit = lower;
  statistics.upperLimit = upper;
}

// The settings of the optimization of a move, the same for a move of one and of three channels.
template <typename T>
void bindMoveSettings(nanobind::class_<MoveStatistics<T>>& statistics)
{
  using Statistics = MoveStatistics<T>;
  statistics
      .def_prop_rw("max_change", moveSetting(&Statistics::maxChange),
                   [](Statistics& s, const T& value)
                   {
                     requireMoveStep("max_change", value);
                     s.maxChange = value;
                   })
      .def_prop_rw("target_acceptance", moveSetting(&Statistics::targetAcceptance),
                   [](Statistics& s, const T& value)
                   {
                     // the measured acceptance is divided by it: with zero a move that is never accepted grew its
                     // step at every optimization
                     if (!isFiniteSetting(value) || !everySetting(value, [](double v) { return v > 0.0 && v <= 1.0; }))
                       throw std::invalid_argument("target_acceptance must be above 0 and at most 1");
                     s.targetAcceptance = value;
                   })
      .def_prop_rw("lower_limit", moveSetting(&Statistics::lowerLimit),
                   [](Statistics& s, const T& value) { setMoveLimits(s, value, s.upperLimit); })
      .def_prop_rw("upper_limit", moveSetting(&Statistics::upperLimit),
                   [](Statistics& s, const T& value) { setMoveLimits(s, s.lowerLimit, value); })
      .def("set_limits", &setMoveLimits<T>, nanobind::arg("lower_limit"), nanobind::arg("upper_limit"),
           "Set the two limits of the maximum change together.")
      .def_rw("optimize", &Statistics::optimize);
}

// The blocking spheres of a component, held to what the readers of an input and of a '.block' file ask: a negative
// radius was squared into a sphere of its size, and a position or a radius that is no finite number blocked every move.
std::vector<double4> checkedBlockingPockets(std::vector<double4> pockets)
{
  for (std::size_t i = 0; i != pockets.size(); ++i)
  {
    try
    {
      BlockingPockets::requireSphere(pockets[i], std::format("sphere {}", i));
    }
    catch (const std::runtime_error& error)
    {
      throw std::invalid_argument(error.what());
    }
  }
  return pockets;
}

// A move of the whole system (the volume, hybrid Monte Carlo, a reaction) is given to the system. It is drawn through
// the tables of the components, and was taken there, but whether the framework can follow a change of the volume and
// what the averages of an ensemble hold is decided from the table of the system: the box of a rigid framework was
// scaled without its atoms, and the enthalpy of adsorption missed the term p V.
void requireComponentMoves(const MCMoveProbabilities& probabilities)
{
  for (const auto& [name, move] : moveTypeNames)
  {
    if (!isMoveOfTheSystem(move) || !(probabilities.getProbability(move) > 0.0)) continue;
    throw std::invalid_argument(std::format("Component: the move {} is one of the whole system: give its probability "
                                            "to the system ('system_probabilities')",
                                            name));
  }
}

// The limits of an energy histogram are finite numbers: an infinite upper limit lies above every lower one, was
// taken, and gave bins of an infinite width.
std::pair<double, double> finiteEnergyRange(std::pair<double, double> range)
{
  if (!isFiniteValue(range.first) || !isFiniteValue(range.second))
  {
    throw std::invalid_argument("PropertyEnergyHistogram: the limits of value_range must be finite");
  }
  return range;
}

// What an equation of state is computed from, checked where Python hands it over: before anything is computed and,
// for the components of the caller, before one of them is written to. A temperature that is not positive divided
// by zero or took the root of a negative reduced temperature; a negative pressure or mole fraction gave a
// co-volume that is not positive, which is taken for an ideal gas, of a negative density; and a value that is not
// a finite number went through (a NaN ended in compressibilities that were read past the roots of the cubic).
void requireFluidStatePoint(const char* owner, double temperature, double pressure)
{
  if (!isFiniteValue(temperature) || !(temperature > 0.0))
  {
    throw std::invalid_argument(std::format("{}: the temperature must be positive and finite", owner));
  }
  if (!isFiniteValue(pressure) || !(pressure >= 0.0))
  {
    throw std::invalid_argument(std::format("{}: the pressure must be finite and not negative", owner));
  }
}

// (critical constants that are not positive are those of a component without an equation of state, an ideal gas,
// and the acentric factor of a real fluid may be negative: of these only finiteness is asked)
void requireFluidComponent(const char* owner, double criticalTemperature, double criticalPressure,
                           double acentricFactor, double molFraction)
{
  if (!isFiniteValue(criticalTemperature) || !isFiniteValue(criticalPressure) || !isFiniteValue(acentricFactor))
  {
    throw std::invalid_argument(
        std::format("{}: the critical temperature, the critical pressure and the acentric factor must be finite",
                    owner));
  }
  if (!isFiniteValue(molFraction) || !(molFraction >= 0.0))
  {
    throw std::invalid_argument(std::format("{}: the mole fraction must be finite and not negative", owner));
  }
}
}  // namespace

#define EXPAND_MODULE(name) NB_MODULE(name, m)
EXPAND_MODULE(MODULE_NAME)
{
  nanobind::class_<EquationOfState> eos(m, "EquationOfState");

    nanobind::class_<EquationOfState::FluidInput>(eos, "FluidInput")
        .def("__init__",
            [](EquationOfState::FluidInput* input, double critical_temperature, double critical_pressure,
               double acentric_factor, double mol_fraction, bool swappable)
            {
              requireFluidComponent("FluidInput", critical_temperature, critical_pressure, acentric_factor,
                                    mol_fraction);
              new (input) EquationOfState::FluidInput{critical_temperature, critical_pressure, acentric_factor,
                                                      mol_fraction, swappable};
            },
            nanobind::arg("critical_temperature"), 
            nanobind::arg("critical_pressure"),
            nanobind::arg("acentric_factor"), 
            nanobind::arg("mol_fraction") = 1.0,
            nanobind::arg("swappable") = true)
        .def_rw("critical_temperature", &EquationOfState::FluidInput::criticalTemperature)
        .def_rw("critical_pressure", &EquationOfState::FluidInput::criticalPressure)
        .def_rw("acentric_factor", &EquationOfState::FluidInput::acentricFactor)
        .def_rw("mol_fraction", &EquationOfState::FluidInput::molFraction)
        .def_rw("swappable", &EquationOfState::FluidInput::swappable);

    nanobind::enum_<EquationOfState::Type>(eos, "EquationOfStateType", nanobind::is_arithmetic())
        .value("PENG_ROBINSON", EquationOfState::Type::PengRobinson)
        .value("PENG_ROBINSON_GASEM", EquationOfState::Type::PengRobinsonGasem)
        .value("SOAVE_REDLICH_KWONG", EquationOfState::Type::SoaveRedlichKwong);

    nanobind::enum_<EquationOfState::MixingRules>(eos, "MixingRules", nanobind::is_arithmetic())
        .value("VAN_DER_WAALS", EquationOfState::MixingRules::VanDerWaals);

    nanobind::enum_<EquationOfState::FluidState>(eos, "FluidState", nanobind::is_arithmetic())
        .value("UNKNOWN", EquationOfState::FluidState::Unknown)
        .value("SUPER_CRITICAL_FLUID", EquationOfState::FluidState::SuperCriticalFluid)
        .value("VAPOR", EquationOfState::FluidState::Vapor)
        .value("LIQUID", EquationOfState::FluidState::Liquid)
        .value("VAPOR_LIQUID", EquationOfState::FluidState::VaporLiquid)
        .value("GAS", EquationOfState::FluidState::Gas);

    nanobind::class_<EquationOfState::FluidResult>(eos, "FluidResult")
        .def(nanobind::init<double, std::optional<double>, EquationOfState::FluidState>(),
             nanobind::arg("compressibility"), nanobind::arg("fugacity_coefficient"), nanobind::arg("fluid_state"))
        .def_rw("compressibility", &EquationOfState::FluidResult::compressibility)
        .def_rw("fugacity_coefficient", &EquationOfState::FluidResult::fugacityCoefficient)
        .def_rw("fluid_state", &EquationOfState::FluidResult::fluidState);

    // The components are the caller's objects: bound as a 'std::vector<Component>&' the list was copied, the
    // fugacity coefficients and excess molecules were written to the copy, and the copy was dropped.
    eos.def(
        "__init__",
        [](EquationOfState* self, EquationOfState::Type type, EquationOfState::MixingRules rules, double temperature,
           double pressure, const SimulationBox& box, double heliumVoidFraction, nanobind::list given)
        {
          std::vector<Component> components;
          for (nanobind::handle item : given) components.push_back(nanobind::cast<const Component&>(item));
          // (all of it before the equation of state is made, and so before a component of the caller is set)
          requireFluidStatePoint("EquationOfState", temperature, pressure);
          if (!isFiniteValue(heliumVoidFraction))
          {
            throw std::invalid_argument("EquationOfState: helium_void_fraction must be finite");
          }
          for (const Component& component : components)
          {
            requireFluidComponent("EquationOfState", component.criticalTemperature, component.criticalPressure,
                                  component.acentricFactor, component.molFraction);
          }
          // The fluid is made of the components that a move inserts, which a system decides and Python can not
          // set: components that are in no system are none of them swappable, and the equation of state then
          // skipped every one and took the coefficients they had away. Such a list is the fluid as it is given.
          // A coefficient that was computed before (by the system, with Peng-Robinson) is computed again with the
          // equation asked for here, where it was kept for being there; one that was given is kept.
          const bool anySwappable =
              std::ranges::any_of(components, [](const Component& component) { return component.swappable; });
          std::vector<char> partOfFluid(components.size());
          for (std::size_t i = 0; i < components.size(); ++i)
          {
            if (!anySwappable) components[i].swappable = true;
            partOfFluid[i] = components[i].swappable;
            if (components[i].swappable && !components[i].fugacityCoefficientGiven)
            {
              components[i].fugacityCoefficient = std::nullopt;
            }
          }
          new (self) EquationOfState(type, rules, temperature, pressure, box, heliumVoidFraction, components);
          std::size_t index = 0;
          for (nanobind::handle item : given)
          {
            Component& component = nanobind::cast<Component&>(item);
            // (a component that is no part of the fluid keeps what it has)
            if (!partOfFluid[index])
            {
              ++index;
              continue;
            }
            component.fugacityCoefficient = components[index].fugacityCoefficient;
            // (with the volume of the box that was given here: the excess loadings of a system are scaled from it)
            component.amountOfExcessMolecules = components[index].amountOfExcessMolecules;
            component.excessReferenceVolume = components[index].excessReferenceVolume;
            component.bulkFluidDensity = components[index].bulkFluidDensity;
            component.compressibility = components[index].compressibility;
            ++index;
          }
        },
        nanobind::arg("type"), nanobind::arg("mixing_rules"), nanobind::arg("temperature"),
        nanobind::arg("pressure"), nanobind::arg("simulation_box"), nanobind::arg("helium_void_fraction"),
        nanobind::arg("components"),
        "Computes the fugacity coefficients and excess molecules of the given components, and sets them on those "
        "components. The fluid is made of the swappable components of the list, or of all of them when none is "
        "(components that are in no system). A coefficient given to a component is kept. A run uses the coefficients "
        "that are set here on the components of its system, unless a mole fraction of the system is changed or a "
        "coefficient is set to None afterwards: those that were not given are then computed again, with the "
        "Peng-Robinson equation.")
       .def_static("compute_fluid_properties",
         [](double temperature, double pressure, const std::vector<EquationOfState::FluidInput>& properties,
            EquationOfState::Type type, EquationOfState::MixingRules mixing_rules, bool vapor_root)
         {
           // (the fields of a FluidInput can be set after it was made: they are checked here, where they are used)
           requireFluidStatePoint("EquationOfState.compute_fluid_properties", temperature, pressure);
           for (const EquationOfState::FluidInput& input : properties)
           {
             requireFluidComponent("EquationOfState.compute_fluid_properties", input.criticalTemperature,
                                   input.criticalPressure, input.acentricFactor, input.molFraction);
           }
           return EquationOfState::computeFluidProperties(temperature, pressure, properties, type, mixing_rules,
                                                          vapor_root);
         },
         nanobind::arg("temperature"), 
         nanobind::arg("pressure"),
         nanobind::arg("properties"),
         nanobind::arg("type") = EquationOfState::Type::PengRobinson,
         nanobind::arg("mixing_rules") = EquationOfState::MixingRules::VanDerWaals,
         nanobind::arg("vapor_root") = false);

  nanobind::class_<RandomNumber>(m, "RandomNumber")
    .def(nanobind::init<std::size_t>(), 
         nanobind::arg("seed") = 12);

  nanobind::class_<Atom>(m, "Atom")
      .def(nanobind::init<>())
      .def(
          "__init__",
          [](Atom* atom, double3 position, double charge, double scaling, std::uint32_t molecule_id,
             std::uint16_t type, std::uint8_t component_id, std::uint8_t group_id, bool is_fractional)
          {
            // the group id is a 1-based index into the per-group dU/dlambda arrays (0: not tracked); the bit-field
            // holds up to 15, and a larger one than there are groups indexed those arrays out of bounds
            if (group_id > maximumNumberOfDUDlambdaGroups)
            {
              throw std::invalid_argument(std::format("Atom: group_id must be at most {} (0: no dU/dlambda group)",
                                                      maximumNumberOfDUDlambdaGroups));
            }
            // (a coordinate, charge or scaling that is not a finite number went into every energy of the atom)
            if (!isFiniteValue(position.x) || !isFiniteValue(position.y) || !isFiniteValue(position.z))
              throw std::invalid_argument("Atom: the position must be finite");
            if (!isFiniteValue(charge)) throw std::invalid_argument("Atom: the charge must be finite");
            if (!isFiniteValue(scaling)) throw std::invalid_argument("Atom: the scaling must be finite");
            new (atom) Atom(position, charge, scaling, molecule_id, type, component_id, group_id,
                            static_cast<std::uint8_t>(is_fractional));
          },
          nanobind::arg("position"), nanobind::arg("charge") = 0.0, nanobind::arg("scaling") = 1.0,
          nanobind::arg("molecule_id") = 0, nanobind::arg("type") = 0, nanobind::arg("component_id") = 0,
          nanobind::arg("group_id") = 0, nanobind::arg("is_fractional") = false)
      .def_prop_rw("position",
          [](const Atom &a) -> double3 { return a.position; },
          [](Atom &a, const double3 &value)
          {
            if (!isFiniteValue(value.x) || !isFiniteValue(value.y) || !isFiniteValue(value.z))
              throw std::invalid_argument("Atom: the position must be finite");
            a.position = value;
          })
      .def_prop_rw(
          "charge", [](const Atom& a) { return a.charge; },
          [](Atom& a, double charge)
          {
            if (!isFiniteValue(charge)) throw std::invalid_argument("Atom: the charge must be finite");
            a.charge = charge;
          },
          "The charge of the atom [e].")
      .def_prop_rw(
          "type", [](const Atom& a) { return static_cast<std::size_t>(a.type); },
          [](Atom& a, std::uint16_t type) { a.type = type; }, "The index of the pseudo-atom of the atom.")
      .def_prop_ro("molecule_id", [](const Atom& a) { return static_cast<std::size_t>(a.moleculeId); })
      .def_prop_ro("component_id", [](const Atom& a) { return static_cast<std::size_t>(a.componentId); })
      .def_ro("scaling_vdw", &Atom::scalingVDW, "The scaling of the Van der Waals interactions of the atom.")
      .def_ro("scaling_coulomb", &Atom::scalingCoulomb, "The scaling of the Coulomb interactions of the atom.")
      .def_prop_ro("is_fractional", [](const Atom& a) { return a.isFractional != 0; },
                   "Whether the atom is of a fractional molecule.")
      .def("__repr__", &Atom::repr);

  nanobind::class_<SimulationBox> simulationBox(m, "SimulationBox");
  nanobind::enum_<SimulationBox::Type>(simulationBox, "SimulationBoxType", nanobind::is_arithmetic())
      .value("RECTANGULAR", SimulationBox::Type::Rectangular)
      .value("TRICLINIC", SimulationBox::Type::Triclinic);

  simulationBox
      .def(
          "__init__",
          [](SimulationBox* box, double a, double b, double c)
          {
            checkedBox(a, b, c, 90.0, 90.0, 90.0, std::nullopt);
            new (box) SimulationBox(a, b, c);
          },
          nanobind::arg("a"), nanobind::arg("b"), nanobind::arg("c"))
      // the angles in degrees (as documented, and as a CIF file gives them); the C++ constructors take radians
      .def(
          "__init__",
          [](SimulationBox* box, double a, double b, double c, double alpha, double beta, double gamma)
          { new (box) SimulationBox(checkedBox(a, b, c, alpha, beta, gamma, std::nullopt)); },
          nanobind::arg("a"), nanobind::arg("b"), nanobind::arg("c"), nanobind::arg("alpha"), nanobind::arg("beta"),
          nanobind::arg("gamma"))
      .def(
          "__init__",
          [](SimulationBox* box, double a, double b, double c, double alpha, double beta, double gamma,
             SimulationBox::Type type)
          { new (box) SimulationBox(checkedBox(a, b, c, alpha, beta, gamma, type)); },
          nanobind::arg("a"), nanobind::arg("b"), nanobind::arg("c"), nanobind::arg("alpha"), nanobind::arg("beta"),
          nanobind::arg("gamma"), nanobind::arg("type"))
      // A rectangular box reads the diagonal of its cell alone (the minimum image, the wrap): a tilted cell that is
      // called rectangular has the images of another box.
      .def(
          "__init__",
          [](SimulationBox* box, const double3x3& cell, SimulationBox::Type type)
          {
            if (type == SimulationBox::Type::Rectangular && !cellIsDiagonal(cell))
            {
              throw std::invalid_argument(
                  "SimulationBox: a cell with off-diagonal elements or a negative diagonal is not RECTANGULAR");
            }
            for (double element : {cell.ax, cell.ay, cell.az, cell.bx, cell.by, cell.bz, cell.cx, cell.cy, cell.cz})
            {
              if (!isFiniteValue(element)) throw std::invalid_argument("SimulationBox: the cell must be finite");
            }
            // (a left-handed cell has a negative determinant, which is the volume of the box: the densities, the
            // pressure and the tail corrections of such a box had the wrong sign)
            const double determinant = cell.determinant();
            if (!isFiniteValue(determinant) || !(determinant > 0.0))
              throw std::invalid_argument(
                  "SimulationBox: the cell must be right-handed with a volume (a positive determinant)");
            new (box) SimulationBox(cell, type);
          },
          nanobind::arg("cell"), nanobind::arg("type"))
      .def_prop_rw(
          "type", [](const SimulationBox& box) { return box.type; },
          [](SimulationBox& box, SimulationBox::Type type)
          {
            if (type == SimulationBox::Type::Rectangular && !cellIsDiagonal(box.cell))
            {
              throw std::invalid_argument(
                  "SimulationBox: a cell with off-diagonal elements or a negative diagonal is not RECTANGULAR");
            }
            box.type = type;
          })
      .def_ro("length_a", &SimulationBox::lengthA)
      .def_ro("length_b", &SimulationBox::lengthB)
      .def_ro("length_c", &SimulationBox::lengthC)
      .def_ro("volume", &SimulationBox::volume);

  nanobind::class_<VDWParameters> vdwParameters(m, "VDWParameters");
  nanobind::enum_<VDWParameters::Type>(vdwParameters, "Type", nanobind::is_arithmetic())
      .value("NONE", VDWParameters::Type::None)
      .value("LENNARD_JONES", VDWParameters::Type::LennardJones)
      .value("BUCKINGHAM", VDWParameters::Type::BuckingHam)
      .value("MORSE", VDWParameters::Type::Morse)
      .value("FEYNMAN_HIBBS", VDWParameters::Type::FeynmannHibbs)
      .value("MM3", VDWParameters::Type::MM3)
      .value("BORN_HUGGINS_MEYER", VDWParameters::Type::BornHugginsMeyer)
      .value("LENNARD_JONES_SHIFTED_FORCE", VDWParameters::Type::LennardJonesShiftedForce)
      .value("POTENTIAL_12_6", VDWParameters::Type::Potential12_6)
      .value("POTENTIAL_12_6_2_0", VDWParameters::Type::Potential12_6_2_0)
      .value("CFF_9_6", VDWParameters::Type::CFF9_6)
      .value("CFF_EPSILON_SIGMA", VDWParameters::Type::CFFEpsilonSigma)
      .value("MATSUOKA_CLEMENTI_YOSHIMINE", VDWParameters::Type::MatsuokaClementiYoshimine)
      .value("GENERIC", VDWParameters::Type::Generic)
      .value("PELLENQ_NICHOLSON", VDWParameters::Type::PellenqNicholson)
      .value("PHAST", VDWParameters::Type::PHAST)
      .value("HYDRATED_ION_WATER", VDWParameters::Type::HydratedIonWater)
      .value("MIE", VDWParameters::Type::Mie)
      .value("WEEKS_CHANDLER_ANDERSEN", VDWParameters::Type::WeeksChandlerAndersen)
      .value("LENNARD_JONES_SECOND_ORDER_TAYLOR_SHIFTED", VDWParameters::Type::LennardJonesSecondOrderTaylorShifted)
      .value("LENNARD_JONES_SWITCHED", VDWParameters::Type::LennardJonesSwitched)
      .value("LENNARD_JONES_FORCE_SWITCHED", VDWParameters::Type::LennardJonesForceSwitched)
      .value("REPULSIVE_HARMONIC", VDWParameters::Type::RepulsiveHarmonic);
  vdwParameters
      .def(
          "__init__",
          [](VDWParameters* parameters, double epsilon, double sigma)
          {
            // As the potentials that are made from a list of values: finite, and not negative (the mixing rules
            // take the root of the product of two epsilons). A zero is a site without an interaction.
            if (!isFiniteValue(epsilon) || !isFiniteValue(sigma) || !(epsilon >= 0.0) || !(sigma >= 0.0))
            {
              throw std::invalid_argument("VDWParameters: epsilon and sigma must be finite and not negative");
            }
            new (parameters) VDWParameters(epsilon, sigma);
          },
          nanobind::arg("epsilon"), nanobind::arg("sigma"),
          "A Lennard-Jones potential: epsilon [K] and sigma [Angstrom].")
      .def(
          "__init__",
          [](VDWParameters* parameters, VDWParameters::Type type, const std::vector<double>& values)
          {
            // A list that is longer than the potential has parameters was taken, and its further entries were
            // ignored: a value given to the wrong potential went unnoticed. NONE has no parameters and takes what
            // a force-field file gives it (two zeros, in most).
            const std::size_t count = VDWParameters::parameterMetadata(type).count;
            if (type != VDWParameters::Type::None && values.size() > count)
            {
              throw std::invalid_argument(std::format("VDWParameters: potential '{}' takes {} parameters, but {} "
                                                      "were given",
                                                      VDWParameters::nameOfType(type), count, values.size()));
            }
            try
            {
              new (parameters) VDWParameters(type, values);
            }
            catch (const std::runtime_error& error)
            {
              throw std::invalid_argument(std::format("VDWParameters: {}", error.what()));
            }
          },
          nanobind::arg("type"), nanobind::arg("parameters"),
          "A potential of the given type, with its parameters as in a force-field file (energies in Kelvin, lengths "
          "in Angstrom).")
      .def_ro("type", &VDWParameters::type)
      .def("__repr__", [](const VDWParameters& parameters)
           { return std::format("VDWParameters({})", VDWParameters::nameOfType(parameters.type)); });

  nanobind::class_<PseudoAtom>(m, "PseudoAtom")
      .def("__init__",
           [](PseudoAtom* pseudoAtom, std::string name, bool framework_type, double mass, double charge,
              double polarizability, std::size_t atomic_number, bool print_to_pdb, std::string source)
           {
             // A negative mass or polarizability, and a value that is not a finite number, went into every kinetic
             // energy, charge sum and induced dipole of the atoms of this type. A mass of zero is a massless site.
             if (!isFiniteValue(mass) || !(mass >= 0.0))
               throw std::invalid_argument("PseudoAtom: the mass must be finite and not negative");
             if (!isFiniteValue(charge)) throw std::invalid_argument("PseudoAtom: the charge must be finite");
             if (!isFiniteValue(polarizability) || !(polarizability >= 0.0))
               throw std::invalid_argument("PseudoAtom: the polarizability must be finite and not negative");
             new (pseudoAtom) PseudoAtom(std::move(name), framework_type, mass, charge, polarizability,
                                         atomic_number, print_to_pdb, std::move(source));
           },
           nanobind::arg("name"), 
           nanobind::arg("framework_type"), 
           nanobind::arg("mass"), 
           nanobind::arg("charge"),
           nanobind::arg("polarizability") = 0.0, 
           nanobind::arg("atomic_number") = 6, 
           nanobind::arg("print_to_pdb") = true,
           nanobind::arg("source") = "");

  nanobind::class_<ForceField> forceField(m, "ForceField");
  forceField.def_static(
      "from_file",
      [](const std::string& file_name)
      {
        try
        {
          return ForceField(file_name);
        }
        catch (const nlohmann::json::exception& error)
        {
          throw std::invalid_argument(std::format("ForceField: file '{}': {}", file_name, error.what()));
        }
        catch (const std::runtime_error& error)
        {
          throw std::invalid_argument(error.what());
        }
      },
      nanobind::arg("file_name"),
      "Reads a force field from a file (JSON), as the command-line program reads 'force_field.json'. What "
      "'simulation.json' adds to it (the cutoffs, the charge method) is set on the object.");
  nanobind::enum_<ForceField::MixingRule>(forceField, "MixingRule", nanobind::is_arithmetic())
      .value("LORENTZ_BERTHELOT", ForceField::MixingRule::Lorentz_Berthelot)
      .value("JORGENSEN", ForceField::MixingRule::Jorgensen)
      .value("SIXTH_POWER", ForceField::MixingRule::SixthPower);
  nanobind::enum_<ForceField::ChargeMethod>(forceField, "ChargeMethod", nanobind::is_arithmetic())
      .value("EWALD", ForceField::ChargeMethod::Ewald)
      .value("COULOMB", ForceField::ChargeMethod::Coulomb)
      .value("WOLF", ForceField::ChargeMethod::Wolf)
      .value("DAMPED_SHIFTED_FORCE", ForceField::ChargeMethod::DampedShiftedForce)
      .value("MODIFIED_SHIFTED_FORCE", ForceField::ChargeMethod::ModifiedShiftedForce)
      .value("ZERO_DIPOLE", ForceField::ChargeMethod::ZeroDipole);

  using BinaryInteraction = std::tuple<std::string, std::string, VDWParameters>;
  forceField
      .def(
          "__init__",
          [](ForceField* forceField, std::vector<PseudoAtom> pseudo_atoms, std::vector<VDWParameters> parameters,
             ForceField::MixingRule mixing_rule, double cutoff_framework_vdw, double cutoff_molecule_vdw,
             double cutoff_coulomb, bool shifted, bool tail_corrections, bool use_charge,
             const std::vector<BinaryInteraction>& binary_interactions,
             const std::vector<std::optional<VDWParameters>>& parameters_14,
             const std::vector<BinaryInteraction>& binary_interactions_14)
          {
            if (parameters.size() != pseudo_atoms.size())
            {
              throw std::invalid_argument(
                  std::format("ForceField: {} pseudo-atoms, but {} parameters (one for every pseudo-atom, in the same "
                              "order)",
                              pseudo_atoms.size(), parameters.size()));
            }
            // a cut-off of zero or below divided by zero in the shifts and the tail corrections
            for (const double cutOff : {cutoff_framework_vdw, cutoff_molecule_vdw, cutoff_coulomb})
            {
              if (!isFiniteValue(cutOff) || !(cutOff > 0.0))
                throw std::invalid_argument("ForceField: the cut-offs must be positive and finite");
            }
            if (!parameters_14.empty() && parameters_14.size() != pseudo_atoms.size())
            {
              throw std::invalid_argument(
                  std::format("ForceField: {} pseudo-atoms, but {} entries in parameters_14 (one for every "
                              "pseudo-atom, None where the 1-4 pairs have the regular parameters)",
                              pseudo_atoms.size(), parameters_14.size()));
            }
            // built aside and moved into the Python object at the end: an invalid binary interaction throws out of
            // here, and a force field already constructed in place would never be destroyed
            ForceField built(pseudo_atoms, parameters, mixing_rule, cutoff_framework_vdw, cutoff_molecule_vdw,
                             cutoff_coulomb, shifted, tail_corrections, use_charge);
            ForceField* const self = forceField;
            {
              ForceField* const forceField = &built;

            const bool hasParameters14 =
                std::ranges::any_of(parameters_14, [](const auto& given) { return given.has_value(); });
            if (binary_interactions.empty() && !hasParameters14 && binary_interactions_14.empty())
            {
              new (self) ForceField(std::move(built));
              return;
            }
            // A pair of a zero epsilon or sigma has no interaction, as in the 'BinaryInteractions' of a file (a
            // Lennard-Jones pair of a zero sigma is 1 / sigma^2 in the kernels). The same function as for a file:
            // this was a copy of its first form, which took the Lennard-Jones forms only and changed nothing but
            // the type, so that an MM3, Feynman-Hibbs, Weeks-Chandler-Andersen or CFF pair switched off with a
            // zero kept its type and a sigma of zero, which its kernel divides by (NaN derivatives at every
            // distance), and a Lennard-Jones pair kept the sigma of zero in an entry of no interaction.
            auto normalized = [](VDWParameters pair) { return ForceField::withoutInteractionIfZero(pair); };

            const std::size_t numberOfPseudoAtoms = forceField->numberOfPseudoAtoms;
            auto pairOf = [&](const std::string& nameA, const std::string& nameB)
            {
              const std::optional<std::size_t> indexA = forceField->findPseudoAtom(nameA);
              const std::optional<std::size_t> indexB = forceField->findPseudoAtom(nameB);
              if (!indexA.has_value() || !indexB.has_value())
              {
                throw std::invalid_argument(std::format("ForceField: binary interaction of unknown pseudo-atom '{}'",
                                                        indexA.has_value() ? nameB : nameA));
              }
              return std::pair{*indexA, *indexB};
            };

            // The separate parameters of the 1-4 pairs, as 'parameters14' of a force-field file: the 1-4 table starts
            // as the regular one, takes the parameters that are given, and is mixed like the regular one.
            // The 1-4 pairs that the mixing gave an interaction, as the reader of a force-field file keeps them
            // ('mixedVDW14' there): only for these is the mixed 1-4 pair the one that was meant. With 1-4 parameters
            // for A and a B of no interaction (or of a zero epsilon, or of a form that is not mixed), the mixed 1-4
            // pair is none; a binary interaction A-B was kept from it all the same, and the 1-4 pairs of A and B had
            // no van der Waals interaction although the same force field read from a file has the given one.
            std::vector<bool> mixedVDW14(numberOfPseudoAtoms * numberOfPseudoAtoms, false);
            if (hasParameters14)
            {
              // The regular table is mixed already here, and that of a file is not yet: the mixing leaves a pair of
              // two forms, or of a form without a mixing rule, as it finds it. Such a 1-4 pair kept the regular
              // mixed pair of the two pseudo-atoms, which passed for a mixed 1-4 pair below as well, so that a
              // binary interaction did not replace it. The pairs start without an interaction, as in a file.
              forceField->ensurePair14Table();
              const VDWParameters none(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None);
              for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
                for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
                  if (i != j) forceField->data14[i * numberOfPseudoAtoms + j] = none;
              for (std::size_t i = 0; i < parameters_14.size(); ++i)
              {
                if (parameters_14[i].has_value()) forceField->setPair14SelfInteraction(i, *parameters_14[i]);
              }
              forceField->mixTable(forceField->data14);
              for (std::size_t k = 0; k < std::min(mixedVDW14.size(), forceField->data14.size()); ++k)
                mixedVDW14[k] = forceField->data14[k].type != VDWParameters::Type::None;
            }

            // A pair that is given replaces what the mixing rule made of it, as 'BinaryInteractions' of a force-field
            // file does. It is the 1-4 pair as well, unless that pair is given or one of its pseudo-atoms has 1-4
            // parameters of its own and the mixing gave the pair an interaction (then the mixed 1-4 pair was meant).
            for (const auto& [nameA, nameB, givenPair] : binary_interactions)
            {
              const VDWParameters pair = normalized(givenPair);
              const auto [indexA, indexB] = pairOf(nameA, nameB);
              forceField->data[indexA * numberOfPseudoAtoms + indexB] = pair;
              forceField->data[indexB * numberOfPseudoAtoms + indexA] = pair;
              const bool given14 = std::ranges::any_of(binary_interactions_14, [&](const BinaryInteraction& other)
                                                       {
                                                         const auto [a, b] = pairOf(std::get<0>(other), std::get<1>(other));
                                                         return (a == indexA && b == indexB) || (a == indexB && b == indexA);
                                                       });
              // A mixed 1-4 pair that is none because one of the two has 1-4 parameters of no interaction (type
              // NONE, or a zero epsilon or sigma, which the mixing turns into none for every 1-4 pair of that
              // pseudo-atom) is the pair that was meant as well, as the reader of a force-field file takes it:
              // such a pair was not told apart from one that is none for want of a regular interaction of the
              // partner, and got the full regular interaction of the given pair.
              auto noInteraction14 = [&](std::size_t index)
              {
                return parameters_14[index].has_value() &&
                       ForceField::withoutInteractionIfZero(*parameters_14[index]).type == VDWParameters::Type::None;
              };
              const bool explicit14 =
                  hasParameters14 &&
                  ((mixedVDW14[indexA * numberOfPseudoAtoms + indexB] &&
                    (parameters_14[indexA].has_value() || parameters_14[indexB].has_value())) ||
                   noInteraction14(indexA) || noInteraction14(indexB));
              if (!forceField->data14.empty() && !given14 && !explicit14)
              {
                forceField->data14[indexA * numberOfPseudoAtoms + indexB] = pair;
                forceField->data14[indexB * numberOfPseudoAtoms + indexA] = pair;
              }
            }
            for (const auto& [nameA, nameB, givenPair] : binary_interactions_14)
            {
              const VDWParameters pair = normalized(givenPair);
              const auto [indexA, indexB] = pairOf(nameA, nameB);
              forceField->ensurePair14Table();
              forceField->data14[indexA * numberOfPseudoAtoms + indexB] = pair;
              forceField->data14[indexB * numberOfPseudoAtoms + indexA] = pair;
            }

            // the shifts and the tail corrections are those of the pairs as they are now
            forceField->preComputeDerivedParameters();
            forceField->preComputePotentialShift();
            forceField->preComputeTailCorrection();
            }
            new (self) ForceField(std::move(built));
          },
          nanobind::arg("pseudo_atoms"), nanobind::arg("parameters"),
          nanobind::arg("mixing_rule") = ForceField::MixingRule::Lorentz_Berthelot,
          nanobind::arg("cutoff_framework_vdw") = 12.0, nanobind::arg("cutoff_molecule_vdw") = 12.0,
          nanobind::arg("cutoff_coulomb") = 12.0, nanobind::arg("shifted") = true,
          nanobind::arg("tail_corrections") = false, nanobind::arg("use_charge") = true,
          nanobind::arg("binary_interactions") = std::vector<BinaryInteraction>{},
          nanobind::arg("parameters_14") = std::vector<std::optional<VDWParameters>>{},
          nanobind::arg("binary_interactions_14") = std::vector<BinaryInteraction>{})
      .def("find_pseudo_atom", static_cast<std::optional<std::size_t> (ForceField::*)(const std::string &) const>(&ForceField::findPseudoAtom))
      .def("__repr__", &ForceField::repr)
      .def_ro("pseudo_atoms", &ForceField::pseudoAtoms)
      .def_ro("vdw_parameters", &ForceField::data)
      .def_ro("vdw_parameters_14", &ForceField::data14,
              "The pair parameters of the intramolecular 1-4 pairs, laid out as 'vdw_parameters'; empty when the "
              "1-4 pairs use the regular pair parameters.")
      .def_rw("use_charge", &ForceField::useCharge)
      // The settings below are those of the force field a component or a system is constructed with: both keep
      // their own copy, so a setting is made before the force field is handed to them.
      .def_rw("charge_method", &ForceField::chargeMethod, "How the electrostatic interactions are computed.")
      .def_prop_rw(
          "ewald_precision", [](const ForceField& f) { return f.EwaldPrecision; },
          [](ForceField& f, double precision)
          {
            // (finite as well, here and in the setters below, as the constructor and 'set_ewald_parameters' ask:
            // an infinity is positive, and no number is not known to fail the comparison in this build. An infinite
            // cutoff gave the number of cells of the framework as the conversion of an infinity to an integer, and
            // an infinite beta of the modified shifted force 0 * infinity in its derivatives.)
            if (!isFiniteValue(precision) || !(precision > 0.0))
              throw std::invalid_argument("ewald_precision must be positive and finite");
            f.EwaldPrecision = precision;
            f.automaticEwald = true;
          },
          "The relative precision the Ewald parameters are chosen for [-]; setting it makes the choice automatic.")
      .def_ro("ewald_alpha", &ForceField::EwaldAlpha, "The Ewald damping parameter alpha [1/Angstrom].")
      .def_ro("number_of_wave_vectors", &ForceField::numberOfWaveVectors,
              "The number of wave vectors of the Ewald sum in each direction.")
      .def_ro("automatic_ewald", &ForceField::automaticEwald,
              "Whether alpha and the wave vectors are chosen from 'ewald_precision'.")
      .def(
          "set_ewald_parameters",
          [](ForceField& f, double alpha, int3 numberOfWaveVectors)
          {
            // (an alpha of zero is the undamped form of the methods with a cut-off and no reciprocal part, as in
            // 'EwaldParameters' of a force-field file; it was refused for every method)
            // (and an alpha that is not finite is refused as the force-field file refuses it: an infinity is
            // positive, and no number is not known to fail the comparison in this build)
            if (!isFiniteValue(alpha) || !(alpha > 0.0 || (alpha == 0.0 && f.usesRealSpaceChargeCorrections())))
            {
              throw std::invalid_argument(
                  "set_ewald_parameters: alpha must be positive (or zero for a charge method with a cut-off: Wolf, "
                  "damped or modified shifted force, zero dipole)");
            }
            if (numberOfWaveVectors.x < 0 || numberOfWaveVectors.y < 0 || numberOfWaveVectors.z < 0)
            {
              throw std::invalid_argument("set_ewald_parameters: the number of wave vectors can not be negative");
            }
            f.EwaldAlpha = alpha;
            f.numberOfWaveVectors = numberOfWaveVectors;
            f.automaticEwald = false;
          },
          nanobind::arg("alpha"), nanobind::arg("number_of_wave_vectors"),
          "Fixes the Ewald damping parameter alpha [1/Angstrom] and the number of wave vectors, instead of "
          "choosing them from 'ewald_precision'.")
      .def_prop_rw(
          "modified_shifted_force_beta", [](const ForceField& f) { return f.modifiedShiftedForceBeta; },
          [](ForceField& f, double beta)
          {
            if (!isFiniteValue(beta) || !(beta > 0.0))
              throw std::invalid_argument("modified_shifted_force_beta must be positive and finite");
            f.modifiedShiftedForceBeta = beta;
          },
          "The switching parameter beta of the modified shifted-force charge method [1/Angstrom].")
      .def_rw("omit_ewald_fourier", &ForceField::omitEwaldFourier,
              "Leaves out the Fourier part of the Ewald sum.")
      .def_rw("use_ewald_guest_polarization", &ForceField::useEwaldGuestPolarization,
              "Include reciprocal guest fields and primary-cell exclusions in bond-dipole polarization.")
      .def_rw("compute_polarization", &ForceField::computePolarization, "Whether the polarization energy is computed.")
      .def_rw("omit_inter_polarization", &ForceField::omitInterPolarization,
              "Leaves out the polarization between molecules.")
      .def_rw("omit_inter_interactions", &ForceField::omitInterInteractions,
              "Leaves out the interactions between molecules.")
      // a cutoff that is set is a fixed one, and the shifts and tail corrections that depend on it are made again
      .def_prop_rw(
          "cutoff_framework_vdw", [](const ForceField& f) { return f.cutOffFrameworkVDW; },
          [](ForceField& f, double cutoff)
          {
            if (!isFiniteValue(cutoff) || !(cutoff > 0.0))
              throw std::invalid_argument("cutoff_framework_vdw must be positive and finite");
            f.cutOffFrameworkVDW = cutoff;
            f.cutOffFrameworkVDWAutomatic = false;
            f.preComputeCutOffDependentParameters();
          },
          "The cutoff of the van der Waals interactions with the framework [Å].")
      .def_prop_rw(
          "cutoff_molecule_vdw", [](const ForceField& f) { return f.cutOffMoleculeVDW; },
          [](ForceField& f, double cutoff)
          {
            if (!isFiniteValue(cutoff) || !(cutoff > 0.0))
              throw std::invalid_argument("cutoff_molecule_vdw must be positive and finite");
            f.cutOffMoleculeVDW = cutoff;
            f.cutOffMoleculeVDWAutomatic = false;
            f.preComputeCutOffDependentParameters();
          },
          "The cutoff of the van der Waals interactions between molecules [Å].")
      .def_prop_rw(
          "cutoff_coulomb", [](const ForceField& f) { return f.cutOffCoulomb; },
          [](ForceField& f, double cutoff)
          {
            if (!isFiniteValue(cutoff) || !(cutoff > 0.0))
              throw std::invalid_argument("cutoff_coulomb must be positive and finite");
            f.cutOffCoulomb = cutoff;
            f.cutOffCoulombAutomatic = false;
            f.preComputeCutOffDependentParameters();
          },
          "The cutoff of the real-space electrostatics [Å].");

  nanobind::class_<CIFReader> cifReader(m, "CIFReader");
  cifReader
      .def_static("expand_defined_atoms_to_unit_cell", &CIFReader::expandDefinedAtomsToUnitCell,
           nanobind::arg("simulation_box"), nanobind::arg("space_group_hall_number"),
           nanobind::arg("defined_atoms"),
           nanobind::arg("symmetry_operation_strings") = std::vector<std::string>{});

  nanobind::enum_<FrameworkGroupType>(m, "FrameworkGroupType", nanobind::is_arithmetic())
      .value("FIXED", FrameworkGroupType::Fixed)
      .value("RIGID", FrameworkGroupType::Rigid)
      .value("FLEXIBLE", FrameworkGroupType::Flexible);

  using BondDefinition = std::tuple<std::array<std::string, 2>, BondType, std::vector<double>>;
  using BendDefinition = std::tuple<std::array<std::string, 3>, BendType, std::vector<double>>;
  using TorsionDefinition = std::tuple<std::array<std::string, 4>, TorsionType, std::vector<double>>;
  using GroupDefinition = std::pair<FrameworkGroupType, std::vector<std::size_t>>;

  nanobind::class_<FrameworkDefinition>(m, "FrameworkDefinition")
      .def(
          "__init__",
          [](FrameworkDefinition* definition, bool flexible, const std::vector<BondDefinition>& bonds,
             const std::vector<BendDefinition>& bends, const std::vector<TorsionDefinition>& torsions,
             const std::vector<TorsionDefinition>& improper_torsions, const std::vector<GroupDefinition>& groups,
             bool exclude_intra_12_interactions, bool exclude_intra_13_interactions,
             bool exclude_intra_bond_interactions, bool exclude_intra_bend_interactions,
             double intra_14_van_der_waals_scaling, double intra_14_charge_charge_scaling)
          {
            using Description = nlohmann::basic_json<nlohmann::raspa_map>;
            auto potentials = [](const auto& definitions, const auto& names)
            {
              Description list = Description::array();
              for (const auto& [atomTypes, type, parameters] : definitions)
              {
                Description item = Description::array();
                item.push_back(Description(atomTypes));
                item.push_back(Description(nameOfType(names, type)));
                item.push_back(Description(parameters));
                list.push_back(item);
              }
              return list;
            };

            // (built aside and moved into the Python object at the end: a type without a name throws out of the
            // lists below, and a definition already constructed in place would never be destroyed)
            FrameworkDefinition built{};
            Description& data = built.data;
            data = Description::object();
            data["Type"] = flexible ? "Flexible" : "Rigid";
            if (!bonds.empty()) data["Bonds"] = potentials(bonds, bondTypeNames);
            if (!bends.empty()) data["Bends"] = potentials(bends, bendTypeNames);
            if (!torsions.empty()) data["Torsions"] = potentials(torsions, torsionTypeNames);
            if (!improper_torsions.empty()) data["ImproperTorsions"] = potentials(improper_torsions, torsionTypeNames);
            if (!groups.empty())
            {
              Description list = Description::array();
              for (const auto& [type, atoms] : groups)
              {
                Description group = Description::object();
                group["Type"] = type == FrameworkGroupType::Fixed   ? "Fixed"
                                : type == FrameworkGroupType::Rigid ? "Rigid"
                                                                    : "Flexible";
                group["Atoms"] = atoms;
                list.push_back(group);
              }
              data["Groups"] = list;
            }
            data["ExcludeIntra12Interactions"] = exclude_intra_12_interactions;
            data["ExcludeIntra13Interactions"] = exclude_intra_13_interactions;
            data["ExcludeIntraBondInteractions"] = exclude_intra_bond_interactions;
            data["ExcludeIntraBendInteractions"] = exclude_intra_bend_interactions;
            data["Intra14VanDerWaalsScalingValue"] = intra_14_van_der_waals_scaling;
            data["Intra14ChargeChargeScalingValue"] = intra_14_charge_charge_scaling;
            new (definition) FrameworkDefinition(std::move(built));
          },
          nanobind::arg("flexible") = true, nanobind::arg("bonds") = std::vector<BondDefinition>{},
          nanobind::arg("bends") = std::vector<BendDefinition>{},
          nanobind::arg("torsions") = std::vector<TorsionDefinition>{},
          nanobind::arg("improper_torsions") = std::vector<TorsionDefinition>{},
          nanobind::arg("groups") = std::vector<GroupDefinition>{},
          nanobind::arg("exclude_intra_12_interactions") = true,
          nanobind::arg("exclude_intra_13_interactions") = true,
          nanobind::arg("exclude_intra_bond_interactions") = false,
          nanobind::arg("exclude_intra_bend_interactions") = false,
          nanobind::arg("intra_14_van_der_waals_scaling") = 0.0,
          nanobind::arg("intra_14_charge_charge_scaling") = 0.0,
          "The definition of a flexible framework. A potential is the names of the pseudo-atoms it is between, its "
          "type and the parameters of that type; it applies to every such bond, bend or torsion of the framework. A "
          "group is a type (fixed, rigid or flexible) and the atoms of the framework it holds.")
      .def("__repr__", [](const FrameworkDefinition& definition) { return definition.data.dump(2); });

  nanobind::class_<Framework> framework(m, "Framework");

  nanobind::enum_<CIFReader::UseChargesFrom>(framework, "UseChargesFrom", nanobind::is_arithmetic())
      .value("PSEUDO_ATOMS", CIFReader::UseChargesFrom::PseudoAtoms)
      .value("CIF_FILE", CIFReader::UseChargesFrom::CIF_File)
      .value("CHARGE_EQUILIBRATION", CIFReader::UseChargesFrom::ChargeEquilibration)
      .value("PACMAN", CIFReader::UseChargesFrom::PACMAN)
      .value("PACMAN_DDEC6", CIFReader::UseChargesFrom::PACMAN_DDEC6)
      .value("PACMAN_BADER", CIFReader::UseChargesFrom::PACMAN_Bader)
      .value("PACMAN_CM5", CIFReader::UseChargesFrom::PACMAN_CM5)
      .value("PACMAN_REPEAT", CIFReader::UseChargesFrom::PACMAN_REPEAT);

  framework
      .def_prop_ro("bond_dipoles", [](const Framework& value) { return pythonBonds(value.bondDipoleDefinitions); },
                   "Signed (A, B, Debye) definitions with zero-based expanded unit-cell indices.")
      .def("with_bond_dipoles",
           [](const Framework& value, const std::vector<PythonBond>& bonds)
           {
             Framework copy = value;
             copy.setBondDipoles(bondDefinitions(bonds, copy.unitCellAtoms.size()));
             return copy;
           },
           nanobind::arg("bonds"), "Return a copy with the given bond dipoles for building a new system.")
      .def(
          "__init__",
          [](Framework* framework, const ForceField& force_field, std::string component_name,
             SimulationBox simulation_box, std::size_t space_group_hall_number, const std::vector<Atom>& defined_atoms,
             int3 number_of_unit_cells, const std::optional<FrameworkDefinition>& definition,
             const std::optional<std::string>& definition_file)
          {
            if (definition.has_value() && definition_file.has_value())
            {
              throw std::invalid_argument("Framework: give either a definition or a definition_file, not both");
            }
            // as for a component and a framework from a CIF file: the constructor reads the pseudo-atom of every
            // atom, replicates the cell and divides by its volume without a check of its own
            for (const Atom& atom : defined_atoms)
            {
              if (static_cast<std::size_t>(atom.type) >= force_field.pseudoAtoms.size())
              {
                throw std::invalid_argument(std::format("Framework: an atom has type {}, but the force field has "
                                                        "{} pseudo-atoms",
                                                        static_cast<std::size_t>(atom.type),
                                                        force_field.pseudoAtoms.size()));
              }
            }
            if (number_of_unit_cells.x < 1 || number_of_unit_cells.y < 1 || number_of_unit_cells.z < 1)
            {
              throw std::invalid_argument("Framework: number_of_unit_cells must be at least 1 in every direction");
            }
            if (!isFiniteValue(simulation_box.volume) || !(simulation_box.volume > 0.0))
            {
              throw std::invalid_argument("Framework: the simulation_box must have a positive, finite volume");
            }
            // Built aside and moved into the Python object at the end, as the force field is: the definition was
            // applied to a framework already constructed in place, which was destroyed again for a runtime error
            // alone. Any other exception (a JSON type error of a definition file, no memory) left the object
            // constructed and never destroyed, with its supercell and its topology.
            Framework built(force_field, component_name, simulation_box, space_group_hall_number, defined_atoms,
                            number_of_unit_cells);
            try
            {
              if (definition.has_value()) built.applyFrameworkDefinition(force_field, definition->data);
              if (definition_file.has_value()) built.readFrameworkDefinition(force_field, *definition_file);
            }
            catch (const std::runtime_error& error)
            {
              throw std::invalid_argument(std::format("Framework: {}", error.what()));
            }
            new (framework) Framework(std::move(built));
          },
          nanobind::arg("force_field"), nanobind::arg("component_name"), nanobind::arg("simulation_box"),
          nanobind::arg("space_group_hall_number"), nanobind::arg("defined_atoms"),
          nanobind::arg("number_of_unit_cells"), nanobind::arg("definition") = nanobind::none(),
          nanobind::arg("definition_file") = nanobind::none())
      .def_static(
          "from_cif",
          [](const ForceField& force_field, const std::string& file_name, std::optional<int3> number_of_unit_cells,
             CIFReader::UseChargesFrom use_charges_from, std::optional<std::string> component_name,
             const std::optional<FrameworkDefinition>& definition, const std::optional<std::string>& definition_file,
             const std::optional<std::string>& pacman_charge_type)
          {
            const CIFReader::UseChargesFrom resolved_charges_from =
                resolvePythonUseChargesFrom(use_charges_from, pacman_charge_type);
            std::string content;
            try
            {
              content = readFileContent(file_name, ".cif");
            }
            catch (const std::runtime_error& error)
            {
              throw std::invalid_argument(std::format("Framework: {}", error.what()));
            }
            const std::string name = component_name.value_or(std::filesystem::path(file_name).stem().string());
            return frameworkFromCIF(force_field, content, name, number_of_unit_cells, resolved_charges_from, definition,
                                    definition_file);
          },
          nanobind::arg("force_field"), nanobind::arg("file_name"),
          nanobind::arg("number_of_unit_cells") = nanobind::none(),
          nanobind::arg("use_charges_from") = CIFReader::UseChargesFrom::PseudoAtoms,
          nanobind::arg("component_name") = nanobind::none(), nanobind::arg("definition") = nanobind::none(),
          nanobind::arg("definition_file") = nanobind::none(),
          nanobind::arg("pacman_charge_type") = nanobind::none(),
          "A framework from a CIF file ('.cif' may be left out; the file is also looked for in RASPA_DIR). Without "
          "a number of unit cells the smallest supercell is taken in which the cutoffs of the force field fit. The "
          "name is that of the file unless one is given.")
      .def_static(
          "from_cif_string",
          [](const ForceField& force_field, const std::string& cif, const std::string& component_name,
             std::optional<int3> number_of_unit_cells, CIFReader::UseChargesFrom use_charges_from,
             const std::optional<FrameworkDefinition>& definition, const std::optional<std::string>& definition_file,
             const std::optional<std::string>& pacman_charge_type)
          {
            const CIFReader::UseChargesFrom resolved_charges_from =
                resolvePythonUseChargesFrom(use_charges_from, pacman_charge_type);
            return frameworkFromCIF(force_field, cif, component_name, number_of_unit_cells, resolved_charges_from,
                                    definition, definition_file);
          },
          nanobind::arg("force_field"), nanobind::arg("cif"), nanobind::arg("component_name"),
          nanobind::arg("number_of_unit_cells") = nanobind::none(),
          nanobind::arg("use_charges_from") = CIFReader::UseChargesFrom::PseudoAtoms,
          nanobind::arg("definition") = nanobind::none(), nanobind::arg("definition_file") = nanobind::none(),
          nanobind::arg("pacman_charge_type") = nanobind::none(),
          "A framework from the content of a CIF file, as 'from_cif' makes it from a file.")
      .def_ro("name", &Framework::name)
      .def_ro("rigid", &Framework::rigid, "Whether no atom of the framework moves.")
      .def_ro("simulation_box", &Framework::simulationBox, "The unit cell.")
      .def_ro("space_group_hall_number", &Framework::spaceGroupHallNumber)
      .def_ro("number_of_unit_cells", &Framework::numberOfUnitCells)
      .def_ro("mass", &Framework::mass, "The mass of the framework [amu].")
      .def_ro("unit_cell_mass", &Framework::unitCellMass, "The mass of one unit cell [amu].")
      .def_ro("net_charge", &Framework::netCharge, "The net charge of the framework [e].")
      .def_ro("defined_atoms", &Framework::definedAtoms, "The atoms of the asymmetric unit, in fractional positions.")
      .def_ro("unit_cell_atoms", &Framework::unitCellAtoms, "The atoms of one unit cell, in Cartesian positions.")
      .def_ro("atoms", &Framework::atoms, "The atoms of the supercell, in Cartesian positions.")
      .def_prop_ro("number_of_atoms", [](const Framework& f) { return f.atoms.size(); })
      .def_prop_ro("number_of_fixed_atoms", &Framework::numberOfFixedAtoms)
      .def_prop_ro("number_of_mobile_atoms", &Framework::numberOfMobileAtoms)
      .def_prop_ro("number_of_rigid_groups", &Framework::numberOfRigidGroups)
      .def_ro("connectivity_table", &Framework::connectivityTable, "The bonds of a flexible framework.")
      .def_ro("intra_molecular_potentials", &Framework::intraMolecularPotentials,
              "The bonded terms of a flexible framework, one for every bond, bend and torsion.")
      .def("print", &Framework::printStatus)
      .def("__repr__", &Framework::repr);

  // the zeolites that are built in: the force field needs the pseudo-atoms 'Si' and 'O'
  for (const auto& [name, maker] :
       std::initializer_list<std::pair<const char*, Framework (*)(const ForceField&, int3)>>{
           {"make_mfi", &Framework::makeMFI},
           {"make_itq_29", &Framework::makeITQ29},
           {"make_fau", &Framework::makeFAU},
           {"make_cha", &Framework::makeCHA}})
  {
    framework.def_static(
        name,
        [maker](const ForceField& force_field, int3 number_of_unit_cells)
        {
          if (number_of_unit_cells.x < 1 || number_of_unit_cells.y < 1 || number_of_unit_cells.z < 1)
            throw std::invalid_argument("Framework: number_of_unit_cells must be at least 1 in every direction");
          try
          {
            return maker(force_field, number_of_unit_cells);
          }
          catch (const std::runtime_error& error)
          {
            throw std::invalid_argument(std::format("Framework: {}", error.what()));
          }
        },
        nanobind::arg("force_field"), nanobind::arg("number_of_unit_cells") = int3{1, 1, 1});
  }

  // one keyword for every move of Move.Types. The constructor took twenty positional numbers before, of which the
  // last five were handed to the wrong moves ('widom_probability' set the Gibbs identity change, and so on).
  static const std::string moveProbabilitiesSignatureText = moveProbabilitiesSignature();
  nanobind::class_<MCMoveProbabilities>(m, "MCMoveProbabilities")
      .def(
          "__init__",
          [](MCMoveProbabilities* probabilities, nanobind::kwargs keywords)
          {
            // built aside: an unknown keyword or a value that is not a number throws out of here, and an object
            // already constructed in place would never be destroyed
            MCMoveProbabilities built{};
            for (auto [key, value] : keywords)
            {
              const Move::Types move = moveTypeOfProbabilityKeyword(nanobind::cast<std::string>(key));
              if (!nanobind::isinstance<nanobind::float_>(value) && !nanobind::isinstance<nanobind::int_>(value))
              {
                throw nanobind::type_error("MCMoveProbabilities: a probability is a number");
              }
              setMoveProbability(built, move, nanobind::cast<double>(value));
            }
            new (probabilities) MCMoveProbabilities(std::move(built));
          },
          nanobind::sig(moveProbabilitiesSignatureText.c_str()),
          "The relative probabilities of the Monte Carlo moves, one keyword for every move of Move.Types.")
      .def("__getitem__",
           [](const MCMoveProbabilities& probabilities, Move::Types move) { return probabilities.getProbability(move); })
      .def("__setitem__", &setMoveProbability)
      .def("get_probability",
           [](const MCMoveProbabilities& probabilities, Move::Types move) { return probabilities.getProbability(move); },
           nanobind::arg("move"))
      .def("set_probability", &setMoveProbability, nanobind::arg("move"), nanobind::arg("probability"))
      .def("join", &MCMoveProbabilities::join)
      .def("__repr__", &MCMoveProbabilities::repr);

  // (the table of a system: every way of writing to it is refused, see 'SystemMoveProbabilities')
  nanobind::class_<SystemMoveProbabilities, MCMoveProbabilities>(m, "_SystemMoveProbabilities")
      .def("__setitem__", [](SystemMoveProbabilities&, Move::Types, double) { refuseSystemMoveProbability(); })
      .def(
          "set_probability", [](SystemMoveProbabilities&, Move::Types, double) { refuseSystemMoveProbability(); },
          nanobind::arg("move"), nanobind::arg("probability"))
      .def("join", [](SystemMoveProbabilities&, const MCMoveProbabilities&) { refuseSystemMoveProbability(); });

  nanobind::class_<PropertyLambdaProbabilityHistogram>(m, "PropertyLambdaProbabilityHistogram")
      .def(nanobind::init<>())
      .def(nanobind::init<std::size_t, std::size_t>(), nanobind::arg("number_of_blocks"),
           nanobind::arg("number_of_sample_points"))
      // dimensionless
      .def_prop_rw(
          "bias_factor", [](const PropertyLambdaProbabilityHistogram& p) { return p.biasFactor; },
          [](PropertyLambdaProbabilityHistogram& p, const std::vector<double>& value)
          {
            // one bias per lambda bin: the moves index it by bin
            if (value.size() != p.numberOfSamplePoints)
              throw std::invalid_argument(std::format("bias_factor needs {} values (one per lambda bin), got {}",
                                                      p.numberOfSamplePoints, value.size()));
            // (a bias that is not a finite number went into the acceptance of every lambda move)
            if (!std::ranges::all_of(value, [](double bias) { return isFiniteValue(bias); }))
              throw std::invalid_argument("bias_factor: every value must be finite");
            p.biasFactor = value;
          })
      // dimensionless
      .def_prop_rw(
          "histogram", [](const PropertyLambdaProbabilityHistogram& p) { return p.histogram; },
          [](PropertyLambdaProbabilityHistogram& p, const std::vector<double>& value)
          {
            if (value.size() != p.numberOfSamplePoints)
              throw std::invalid_argument(std::format("histogram needs {} values (one per lambda bin), got {}",
                                                      p.numberOfSamplePoints, value.size()));
            // (the counts of the visits of the bins: the Wang-Landau flatness test and the bias are made of them)
            if (!std::ranges::all_of(value, [](double count) { return isFiniteValue(count) && count >= 0.0; }))
              throw std::invalid_argument("histogram: every value must be finite and not negative");
            p.histogram = value;
          })
      .def_ro("occupancy_total", &PropertyLambdaProbabilityHistogram::occupancyTotal)
      .def_ro("occupancy_count", &PropertyLambdaProbabilityHistogram::occupancyCount)
      // convert result to units of Kelvin
      .def("average_dudlambda",
           [](PropertyLambdaProbabilityHistogram& p) { return Units::EnergyToKelvin * p.averageDuDlambda(); })
      // dimensionless
      .def("result", &PropertyLambdaProbabilityHistogram::result);

  nanobind::class_<ConnectivityTable>(m, "ConnectivityTable")
      .def(nanobind::init<>())
      .def(
          "__init__",
          [](ConnectivityTable* table, std::size_t number_of_beads,
             const std::vector<std::array<std::size_t, 2>>& bonds)
          {
            for (const std::array<std::size_t, 2>& bond : bonds)
            {
              if (bond[0] >= number_of_beads || bond[1] >= number_of_beads || bond[0] == bond[1])
              {
                throw std::invalid_argument(std::format("ConnectivityTable: {}-{} is not a bond between two of the {} "
                                                        "beads",
                                                        bond[0], bond[1], number_of_beads));
              }
            }
            new (table) ConnectivityTable(number_of_beads);
            for (const std::array<std::size_t, 2>& bond : bonds)
            {
              (*table)[bond[0], bond[1]] = true;
              (*table)[bond[1], bond[0]] = true;
            }
          },
          nanobind::arg("number_of_beads"), nanobind::arg("bonds") = std::vector<std::array<std::size_t, 2>>{})
      .def_ro("number_of_beads", &ConnectivityTable::numberOfBeads)
      .def_prop_ro("bonds", &ConnectivityTable::findAllBonds, "The pairs of connected beads.")
      .def_prop_ro("bends", &ConnectivityTable::findAllBends, "The triplets of beads that form a bend.")
      .def_prop_ro("torsions", &ConnectivityTable::findAllTorsions, "The quadruplets of beads that form a torsion.")
      .def("__repr__", &ConnectivityTable::printConnectivityTable);

  // Two terms of the molecule files are left out: the out-of-plane bend, which has no energy yet (it evaluates to
  // zero), and the in-plane MM3 bend, which the bend potential refuses.
  bindIntraMolecularPotential<BondPotential, BondType>(m, "BondPotential", "BondType",
      bondTypeNames,
      BondPotential::numberOfBondParameters);
  bindIntraMolecularPotential<UreyBradleyPotential, UreyBradleyType>(m, "UreyBradleyPotential", "UreyBradleyType",
      {{"FIXED", UreyBradleyType::Fixed}, {"HARMONIC", UreyBradleyType::Harmonic}, {"CORE_SHELL_SPRING", UreyBradleyType::CoreShellSpring}, {"MORSE", UreyBradleyType::Morse}, {"LJ_12_6", UreyBradleyType::LJ_12_6}, {"LENNARD_JONES", UreyBradleyType::LennardJones}, {"BUCKINGHAM", UreyBradleyType::Buckingham}, {"RESTRAINED_HARMONIC", UreyBradleyType::RestrainedHarmonic}, {"QUARTIC", UreyBradleyType::Quartic}, {"CFF_QUARTIC", UreyBradleyType::CFF_Quartic}, {"MM3", UreyBradleyType::MM3}},
      UreyBradleyPotential::numberOfUreyBradleyParameters);
  bindIntraMolecularPotential<BendPotential, BendType>(m, "BendPotential", "BendType",
      bendTypeNames,
      BendPotential::numberOfBendParameters);
  bindIntraMolecularPotential<InversionBendPotential, InversionBendType>(m, "InversionBendPotential", "InversionBendType",
      {{"HARMONIC", InversionBendType::Harmonic}, {"HARMONIC_COSINE", InversionBendType::HarmonicCosine}, {"PLANAR", InversionBendType::Planar}, {"HARMONIC2", InversionBendType::Harmonic2}, {"HARMONIC_COSINE2", InversionBendType::HarmonicCosine2}, {"PLANAR2", InversionBendType::Planar2}, {"MM3", InversionBendType::MM3}},
      InversionBendPotential::numberOfInversionBendParameters);
  bindIntraMolecularPotential<TorsionPotential, TorsionType>(m, "TorsionPotential", "TorsionType",
      torsionTypeNames,
      TorsionPotential::numberOfTorsionParameters);
  bindIntraMolecularPotential<BondBondPotential, BondBondType>(m, "BondBondPotential", "BondBondType",
      {{"CVFF", BondBondType::CVFF}, {"CFF", BondBondType::CFF}},
      BondBondPotential::numberOfBondBondParameters);
  bindIntraMolecularPotential<BondBendPotential, BondBendType>(m, "BondBendPotential", "BondBendType",
      {{"CVFF", BondBendType::CVFF}, {"CFF", BondBendType::CFF}, {"MM3", BondBendType::MM3}, {"TRUNCATED_HARMONIC", BondBendType::TruncatedHarmonic}, {"SCREENED_HARMONIC", BondBendType::ScreenedHarmonic}, {"SCREENED_VESSAL", BondBendType::ScreenedVessal}, {"TRUNCATED_VESSAL", BondBendType::TruncatedVessal}},
      BondBendPotential::numberOfBondBendParameters);
  bindIntraMolecularPotential<BondTorsionPotential, BondTorsionType>(m, "BondTorsionPotential", "BondTorsionType",
      {{"MM3", BondTorsionType::MM3}},
      BondTorsionPotential::numberOfBondTorsionParameters);
  bindIntraMolecularPotential<BendBendPotential, BendBendType>(m, "BendBendPotential", "BendBendType",
      {{"CVFF", BendBendType::CVFF}, {"CFF", BendBendType::CFF}, {"MM3", BendBendType::MM3}},
      BendBendPotential::numberOfBendBendParameters);
  bindIntraMolecularPotential<BendTorsionPotential, BendTorsionType>(m, "BendTorsionPotential", "BendTorsionType",
      {{"SMOOTHED", BendTorsionType::Smoothed}, {"SMOOTHED_THREE_COSINE", BendTorsionType::SmoothedThreeCosine}, {"NICHOLAS", BendTorsionType::Nicholas}, {"CFF", BendTorsionType::CFF}, {"SMOOTHED_CFF", BendTorsionType::SmoothedCFF}, {"SMOOTHED_CFF2", BendTorsionType::SmoothedCFF2}, {"SMOOTHED_CFF3", BendTorsionType::SmoothedCFF3}, {"CVFF", BendTorsionType::CVFF}},
      BendTorsionPotential::numberOfBendTorsionParameters);

  // the pairs of atoms inside a molecule whose non-bonded interaction is given, instead of following from the bonds
  nanobind::class_<VanDerWaalsPotential>(m, "VanDerWaalsPotential")
      .def(
          "__init__",
          [](VanDerWaalsPotential* potential, std::array<std::size_t, 2> identifiers, const VDWParameters& parameters,
             double scaling)
          {
            requireDistinctAtoms(identifiers, "VanDerWaalsPotential");
            if (!isFiniteValue(scaling)) throw std::invalid_argument("VanDerWaalsPotential: the scaling must be finite");
            new (potential) VanDerWaalsPotential(identifiers, parameters, scaling);
          },
          nanobind::arg("identifiers"), nanobind::arg("parameters"), nanobind::arg("scaling") = 1.0)
      .def_ro("identifiers", &VanDerWaalsPotential::identifiers)
      .def_ro("scaling", &VanDerWaalsPotential::scaling);

  nanobind::class_<CoulombPotential>(m, "CoulombPotential")
      .def(
          "__init__",
          [](CoulombPotential* potential, std::array<std::size_t, 2> identifiers, double charge_a, double charge_b,
             double scaling)
          {
            requireDistinctAtoms(identifiers, "CoulombPotential");
            if (!isFiniteValue(charge_a) || !isFiniteValue(charge_b) || !isFiniteValue(scaling))
              throw std::invalid_argument("CoulombPotential: the charges and the scaling must be finite");
            new (potential) CoulombPotential(identifiers, CoulombType::Coulomb, charge_a, charge_b, scaling);
          },
          nanobind::arg("identifiers"), nanobind::arg("charge_a"), nanobind::arg("charge_b"),
          nanobind::arg("scaling") = 1.0)
      .def_ro("identifiers", &CoulombPotential::identifiers)
      .def_ro("scaling", &CoulombPotential::scaling);

  // The CMAP correction of protein force fields: an energy map over two consecutive backbone dihedrals, and the
  // terms that use a map.
  nanobind::class_<CMAPMap>(m, "CMAPMap")
      .def(
          "__init__",
          [](CMAPMap* map, std::string name, std::size_t resolution, std::vector<double> energies)
          {
            if (!std::ranges::all_of(energies, [](double energy) { return isFiniteValue(energy); }))
              throw std::invalid_argument("CMAPMap: the energies must be finite");
            for (double& energy : energies) energy *= Units::KelvinToEnergy;
            try
            {
              new (map) CMAPMap(std::move(name), resolution, std::move(energies));
            }
            catch (const std::runtime_error& error)
            {
              throw std::invalid_argument(error.what());
            }
          },
          nanobind::arg("name"), nanobind::arg("resolution"), nanobind::arg("energies"),
          "A map of resolution x resolution energies [K] over the two angles; the first angle is the slow index.")
      .def_ro("name", &CMAPMap::name)
      .def_ro("resolution", &CMAPMap::resolution)
      .def("__repr__", &CMAPMap::print);

  nanobind::class_<CMAPPotential>(m, "CMAPPotential")
      .def(
          "__init__",
          [](CMAPPotential* potential, std::array<std::size_t, 5> identifiers, std::size_t map_index)
          {
            requireDistinctAtoms(identifiers, "CMAPPotential");
            new (potential) CMAPPotential(identifiers, map_index);
          },
          nanobind::arg("identifiers"), nanobind::arg("map_index"),
           "A CMAP term of the five atoms A, B, C, D, E with the map at 'map_index' of the maps of the potentials.")
      .def_ro("identifiers", &CMAPPotential::identifiers)
      .def_ro("map_index", &CMAPPotential::mapIndex)
      .def("__repr__", &CMAPPotential::print);

  nanobind::class_<ChiralCenter> chiralCenter(m, "ChiralCenter");
  nanobind::enum_<ChiralCenter::Chirality>(chiralCenter, "Chirality", nanobind::is_arithmetic())
      .value("S", ChiralCenter::Chirality::S_Chiral)
      .value("R", ChiralCenter::Chirality::R_Chiral);
  chiralCenter
      .def_ro("identifiers", &ChiralCenter::ids, "The center atom and three of its bonded neighbors.")
      .def_ro("chirality", &ChiralCenter::type, "The handedness the atoms have in the positions of the component.");

  // The bonded terms of a flexible molecule. The bonds are its connectivity: every bond, bend and torsion they form
  // needs a potential (Component checks this).
  nanobind::class_<Potentials::IntraMolecularPotentials>(m, "IntraMolecularPotentials")
      .def(
          "__init__",
          [](Potentials::IntraMolecularPotentials* potentials, std::vector<BondPotential> bonds,
             std::vector<BendPotential> bends, std::vector<TorsionPotential> torsions,
             std::vector<TorsionPotential> improper_torsions, std::vector<UreyBradleyPotential> urey_bradleys,
             std::vector<InversionBendPotential> inversion_bends, std::vector<BondBondPotential> bond_bonds,
             std::vector<BondBendPotential> bond_bends, std::vector<BondTorsionPotential> bond_torsions,
             std::vector<BendBendPotential> bend_bends, std::vector<BendTorsionPotential> bend_torsions,
             std::vector<VanDerWaalsPotential> van_der_waals, std::vector<CoulombPotential> coulombs,
             std::vector<CMAPMap> cmap_maps, std::vector<CMAPPotential> cmaps)
          {
            new (potentials) Potentials::IntraMolecularPotentials();
            potentials->bonds = std::move(bonds);
            potentials->bends = std::move(bends);
            potentials->torsions = std::move(torsions);
            potentials->improperTorsions = std::move(improper_torsions);
            potentials->ureyBradleys = std::move(urey_bradleys);
            potentials->inversionBends = std::move(inversion_bends);
            potentials->bondBonds = std::move(bond_bonds);
            potentials->bondBends = std::move(bond_bends);
            potentials->bondTorsions = std::move(bond_torsions);
            potentials->bendBends = std::move(bend_bends);
            potentials->bendTorsions = std::move(bend_torsions);
            potentials->vanDerWaals = std::move(van_der_waals);
            potentials->coulombs = std::move(coulombs);
            potentials->cmapMaps = std::move(cmap_maps);
            potentials->cmaps = std::move(cmaps);
          },
          nanobind::arg("bonds") = std::vector<BondPotential>{}, nanobind::arg("bends") = std::vector<BendPotential>{},
          nanobind::arg("torsions") = std::vector<TorsionPotential>{},
          nanobind::arg("improper_torsions") = std::vector<TorsionPotential>{},
          nanobind::arg("urey_bradleys") = std::vector<UreyBradleyPotential>{},
          nanobind::arg("inversion_bends") = std::vector<InversionBendPotential>{},
          nanobind::arg("bond_bonds") = std::vector<BondBondPotential>{},
          nanobind::arg("bond_bends") = std::vector<BondBendPotential>{},
          nanobind::arg("bond_torsions") = std::vector<BondTorsionPotential>{},
          nanobind::arg("bend_bends") = std::vector<BendBendPotential>{},
          nanobind::arg("bend_torsions") = std::vector<BendTorsionPotential>{},
          nanobind::arg("van_der_waals") = std::vector<VanDerWaalsPotential>{},
          nanobind::arg("coulombs") = std::vector<CoulombPotential>{},
          nanobind::arg("cmap_maps") = std::vector<CMAPMap>{}, nanobind::arg("cmaps") = std::vector<CMAPPotential>{})
      .def_ro("bonds", &Potentials::IntraMolecularPotentials::bonds)
      .def_ro("bends", &Potentials::IntraMolecularPotentials::bends)
      .def_ro("torsions", &Potentials::IntraMolecularPotentials::torsions)
      .def_ro("improper_torsions", &Potentials::IntraMolecularPotentials::improperTorsions)
      .def_ro("urey_bradleys", &Potentials::IntraMolecularPotentials::ureyBradleys)
      .def_ro("inversion_bends", &Potentials::IntraMolecularPotentials::inversionBends)
      .def_ro("bond_bonds", &Potentials::IntraMolecularPotentials::bondBonds)
      .def_ro("bond_bends", &Potentials::IntraMolecularPotentials::bondBends)
      .def_ro("bond_torsions", &Potentials::IntraMolecularPotentials::bondTorsions)
      .def_ro("bend_bends", &Potentials::IntraMolecularPotentials::bendBends)
      .def_ro("bend_torsions", &Potentials::IntraMolecularPotentials::bendTorsions)
      .def_ro("van_der_waals", &Potentials::IntraMolecularPotentials::vanDerWaals)
      .def_ro("coulombs", &Potentials::IntraMolecularPotentials::coulombs)
      .def_ro("cmap_maps", &Potentials::IntraMolecularPotentials::cmapMaps)
      .def_ro("cmaps", &Potentials::IntraMolecularPotentials::cmaps)
      .def_ro("chiral_centers", &Potentials::IntraMolecularPotentials::chiralCenters);

  nanobind::class_<MoveStatistics<double>> moveStatisticsDouble(m, "MoveStatisticsDouble");
  moveStatisticsDouble
    .def_ro("counts", &MoveStatistics<double>::counts)
    .def_ro("constructed", &MoveStatistics<double>::constructed)
    .def_ro("accepted", &MoveStatistics<double>::accepted)
    .def_ro("all_counts", &MoveStatistics<double>::allCounts)
    .def_ro("total_counts", &MoveStatistics<double>::totalCounts)
    .def_ro("total_constructed", &MoveStatistics<double>::totalConstructed)
    .def_ro("total_accepted", &MoveStatistics<double>::totalAccepted);
  bindMoveSettings(moveStatisticsDouble);

  nanobind::class_<MoveStatistics<double3>> moveStatisticsDouble3(m, "MoveStatisticsDouble3");
  moveStatisticsDouble3
    .def_ro("counts", &MoveStatistics<double3>::counts)
    .def_ro("constructed", &MoveStatistics<double3>::constructed)
    .def_ro("accepted", &MoveStatistics<double3>::accepted)
    .def_ro("all_counts", &MoveStatistics<double3>::allCounts)
    .def_ro("total_counts", &MoveStatistics<double3>::totalCounts)
    .def_ro("total_constructed", &MoveStatistics<double3>::totalConstructed)
    .def_ro("total_accepted", &MoveStatistics<double3>::totalAccepted);
  bindMoveSettings(moveStatisticsDouble3);

  nanobind::class_<Move> move(m, "Move");
    move.def(nanobind::init());
    nanobind::enum_<Move::Types> moveTypes(move, "Types", nanobind::is_arithmetic());
    for (const auto& [moveName, moveType] : moveTypeNames) moveTypes.value(moveName, moveType);

    nanobind::class_<MCMoveStatistics>(m, "MCMoveStatistics")
        // the statistics held by the object, not a copy of them: 'stats[MoveTypes.Translation].max_change = 0.5'
        // has to change the move
        .def("__getitem__",
             [](nanobind::handle self, Move::Types i)
             {
               MCMoveStatistics& statistics = nanobind::cast<MCMoveStatistics&>(self);
               return std::visit([&](auto& held)
                                 { return nanobind::cast(&held, nanobind::rv_policy::reference_internal, self); },
                                 statistics.stats[std::to_underlying(i)]);
             })
        .def("__repr__", &MCMoveStatistics::repr);

    nanobind::class_<WidomData>(m, "WidomData")
        .def_ro("total", &WidomData::total)
        .def_ro("excess", &WidomData::excess)
        .def_ro("ideal_gas", &WidomData::idealGas);

    nanobind::class_<PropertyWidom>(m, "PropertyWidom")
        .def("result", &PropertyWidom::result)
        // convert result to units of Kelvin
        .def(
            "chemical_potential_result", [](PropertyWidom& p, double T)
            { return Units::EnergyToKelvin * p.chemicalPotentialResult(1.0 / (Units::KB * checkedTemperature(T))); },
            nanobind::arg("temperature"))
        // convert result to units of Pascal
        .def(
            "fugacity_result", [](PropertyWidom& p, double T)
            { return Units::PressureConversionFactor * p.fugacityResult(1.0 / (Units::KB * checkedTemperature(T))); },
            nanobind::arg("temperature"));

    nanobind::class_<PropertyGibbsWidom>(m, "PropertyGibbsWidom")
        .def("result", &PropertyGibbsWidom::result)
        // convert result to units of Kelvin
        .def(
            "chemical_potential_result", [](PropertyGibbsWidom& p, double T)
            { return Units::EnergyToKelvin * p.chemicalPotentialResult(1.0 / (Units::KB * checkedTemperature(T))); },
            nanobind::arg("temperature"))
        // convert result to units of Pascal
        .def(
            "fugacity_result", [](PropertyGibbsWidom& p, double T)
            { return Units::PressureConversionFactor * p.fugacityResult(1.0 / (Units::KB * checkedTemperature(T))); },
            nanobind::arg("temperature"));

    // (bound before the component, which has it as a default)
  nanobind::enum_<PartitionFunction::Source>(m, "ThermochemicalDatabase", nanobind::is_arithmetic())
      .value("NASA", PartitionFunction::Source::NASA)
      .value("JANAF", PartitionFunction::Source::JANAF);
  m.def(
      "ln_partition_function",
      [](const std::string& species, double temperature, PartitionFunction::Source database)
      {
        if (!PartitionFunction::contains(species, database))
        {
          throw std::invalid_argument(std::format("no thermochemical data for species '{}' in the database", species));
        }
        if (!isFiniteValue(temperature) || !(temperature > 0.0))
          throw std::invalid_argument("ln_partition_function: the temperature must be positive and finite");
        return PartitionFunction::logPartitionFunction(species, temperature, database);
      },
      nanobind::arg("species"), nanobind::arg("temperature"),
      nanobind::arg("database") = PartitionFunction::Source::NASA,
      "The logarithm of the partition function of an isolated molecule of the species at the temperature [K], from "
      "the NASA polynomials (with the JANAF tables behind them) or from the JANAF tables only.");
  m.def(
      "has_thermochemical_data",
      [](const std::string& species, PartitionFunction::Source database)
      { return PartitionFunction::contains(species, database); },
      nanobind::arg("species"), nanobind::arg("database") = PartitionFunction::Source::NASA);

    nanobind::class_<MoleculePropertiesSettings>(m, "MoleculePropertiesSettings")
        .def(
            "__init__",
            [](MoleculePropertiesSettings* settings, std::size_t sample_every, std::optional<std::size_t> write_every,
               std::size_t number_of_bins, double bond_range, std::optional<double> end_to_end_range,
               double end_to_end_bin_width)
            {
              // (a range or a bin width that is not finite has no bins: the index of a sample is a division by it;
              // a range that is given is positive, which the property asks as well, when a system is made with it)
              if (sample_every == 0 || number_of_bins == 0 || !isFiniteValue(bond_range) || !(bond_range > 0.0) ||
                  !isFiniteValue(end_to_end_bin_width) || !(end_to_end_bin_width > 0.0) ||
                  (end_to_end_range.has_value() && (!isFiniteValue(*end_to_end_range) || !(*end_to_end_range > 0.0))))
              {
                throw std::invalid_argument("MoleculePropertiesSettings: sample_every, number_of_bins, bond_range, "
                                            "end_to_end_bin_width and an end_to_end_range that is given must be "
                                            "positive and finite");
              }
              new (settings) MoleculePropertiesSettings();
              settings->sampleEvery = sample_every;
              settings->writeEvery = write_every;
              settings->numberOfBins = number_of_bins;
              settings->bondRange = bond_range;
              settings->endToEndRange = end_to_end_range;
              settings->endToEndBinWidth = end_to_end_bin_width;
            },
            nanobind::arg("sample_every") = 10, nanobind::arg("write_every") = nanobind::none(),
            nanobind::arg("number_of_bins") = 128, nanobind::arg("bond_range") = 4.0,
            nanobind::arg("end_to_end_range") = nanobind::none(), nanobind::arg("end_to_end_bin_width") = 0.25,
            "Histograms of the bond lengths (up to 'bond_range' [Angstrom]), the bend and torsion angles, and the "
            "end-to-end distance (up to 'end_to_end_range', by default the contour length, in bins of "
            "'end_to_end_bin_width' [Angstrom]).")
        .def_ro("sample_every", &MoleculePropertiesSettings::sampleEvery)
        .def_ro("write_every", &MoleculePropertiesSettings::writeEvery)
        .def_ro("number_of_bins", &MoleculePropertiesSettings::numberOfBins)
        .def_ro("bond_range", &MoleculePropertiesSettings::bondRange)
        .def_ro("end_to_end_range", &MoleculePropertiesSettings::endToEndRange)
        .def_ro("end_to_end_bin_width", &MoleculePropertiesSettings::endToEndBinWidth);

    nanobind::class_<MoleculeShapeSettings>(m, "MoleculeShapeSettings")
        .def(
            "__init__",
            [](MoleculeShapeSettings* settings, std::size_t sample_every, std::optional<std::size_t> write_every,
               std::size_t number_of_bins, bool mass_weighted, std::optional<double> radius_of_gyration_range,
               double radius_of_gyration_bin_width)
            {
              if (sample_every == 0 || number_of_bins == 0 || !isFiniteValue(radius_of_gyration_bin_width) ||
                  !(radius_of_gyration_bin_width > 0.0) ||
                  (radius_of_gyration_range.has_value() &&
                   (!isFiniteValue(*radius_of_gyration_range) || !(*radius_of_gyration_range > 0.0))))
              {
                throw std::invalid_argument("MoleculeShapeSettings: sample_every, number_of_bins, "
                                            "radius_of_gyration_bin_width and a radius_of_gyration_range that is "
                                            "given must be positive and finite");
              }
              new (settings) MoleculeShapeSettings();
              settings->sampleEvery = sample_every;
              settings->writeEvery = write_every;
              settings->numberOfBins = number_of_bins;
              settings->massWeighted = mass_weighted;
              settings->radiusOfGyrationRange = radius_of_gyration_range;
              settings->radiusOfGyrationBinWidth = radius_of_gyration_bin_width;
            },
            nanobind::arg("sample_every") = 10, nanobind::arg("write_every") = nanobind::none(),
            nanobind::arg("number_of_bins") = 128, nanobind::arg("mass_weighted") = false,
            nanobind::arg("radius_of_gyration_range") = nanobind::none(),
            nanobind::arg("radius_of_gyration_bin_width") = 0.1,
            "The radius of gyration and the shape descriptors, with every atom weighing the same unless "
            "'mass_weighted'.")
        .def_ro("sample_every", &MoleculeShapeSettings::sampleEvery)
        .def_ro("write_every", &MoleculeShapeSettings::writeEvery)
        .def_ro("number_of_bins", &MoleculeShapeSettings::numberOfBins)
        .def_ro("mass_weighted", &MoleculeShapeSettings::massWeighted)
        .def_ro("radius_of_gyration_range", &MoleculeShapeSettings::radiusOfGyrationRange)
        .def_ro("radius_of_gyration_bin_width", &MoleculeShapeSettings::radiusOfGyrationBinWidth);

    nanobind::class_<MoleculeBackboneSettings>(m, "MoleculeBackboneSettings")
        .def(
            "__init__",
            [](MoleculeBackboneSettings* settings, std::size_t sample_every, std::optional<std::size_t> write_every,
               std::size_t number_of_wave_vectors, double wave_vector_lower_limit, double wave_vector_upper_limit)
            {
              if (sample_every == 0 || number_of_wave_vectors == 0)
              {
                throw std::invalid_argument("MoleculeBackboneSettings: sample_every and number_of_wave_vectors must "
                                            "be positive");
              }
              if (!isFiniteValue(wave_vector_lower_limit) || !isFiniteValue(wave_vector_upper_limit) ||
                  !(wave_vector_lower_limit > 0.0) || !(wave_vector_upper_limit > wave_vector_lower_limit))
              {
                throw std::invalid_argument("MoleculeBackboneSettings: wave_vector_lower_limit must be positive and "
                                            "below wave_vector_upper_limit, and both finite");
              }
              new (settings) MoleculeBackboneSettings();
              settings->sampleEvery = sample_every;
              settings->writeEvery = write_every;
              settings->numberOfWaveVectors = number_of_wave_vectors;
              settings->waveVectorLowerLimit = wave_vector_lower_limit;
              settings->waveVectorUpperLimit = wave_vector_upper_limit;
            },
            nanobind::arg("sample_every") = 10, nanobind::arg("write_every") = nanobind::none(),
            nanobind::arg("number_of_wave_vectors") = 64, nanobind::arg("wave_vector_lower_limit") = 0.01,
            nanobind::arg("wave_vector_upper_limit") = 5.0,
            "The statistics of the backbone; the form factor is on a logarithmic grid of wave vectors [1/Angstrom].")
        .def_ro("sample_every", &MoleculeBackboneSettings::sampleEvery)
        .def_ro("write_every", &MoleculeBackboneSettings::writeEvery)
        .def_ro("number_of_wave_vectors", &MoleculeBackboneSettings::numberOfWaveVectors)
        .def_ro("wave_vector_lower_limit", &MoleculeBackboneSettings::waveVectorLowerLimit)
        .def_ro("wave_vector_upper_limit", &MoleculeBackboneSettings::waveVectorUpperLimit);

    nanobind::class_<EndToEndACFSettings>(m, "EndToEndACFSettings")
        .def(
            "__init__",
            [](EndToEndACFSettings* settings, std::size_t sample_every, std::optional<std::size_t> write_every,
               std::size_t number_of_block_elements)
            {
              if (sample_every == 0 || number_of_block_elements < 2)
              {
                throw std::invalid_argument("EndToEndACFSettings: sample_every must be positive and "
                                            "number_of_block_elements at least 2");
              }
              new (settings) EndToEndACFSettings();
              settings->sampleEvery = sample_every;
              settings->writeEvery = write_every;
              settings->numberOfBlockElements = number_of_block_elements;
            },
            nanobind::arg("sample_every") = 10, nanobind::arg("write_every") = nanobind::none(),
            nanobind::arg("number_of_block_elements") = 25,
            "The autocorrelation function of the end-to-end vector, by the order-N scheme.")
        .def_ro("sample_every", &EndToEndACFSettings::sampleEvery)
        .def_ro("write_every", &EndToEndACFSettings::writeEvery)
        .def_ro("number_of_block_elements", &EndToEndACFSettings::numberOfBlockElements);

    nanobind::class_<Component> component(m, "Component");
    nanobind::enum_<Component::Type>(component, "Type", nanobind::is_arithmetic())
        .value("ADSORBATE", Component::Type::Adsorbate)
        .value("CATION", Component::Type::Cation);

    component
        .def_prop_ro("bond_dipoles", [](const Component& value) { return pythonBonds(value.bondDipoles); },
                     "Signed (A, B, Debye) definitions with zero-based molecule indices.")
        .def("with_bond_dipoles",
             [](const Component& value, const std::vector<PythonBond>& bonds)
             {
               Component copy = value;
               copy.bondDipoles = bondDefinitions(bonds, copy.definedAtoms.size());
               if (copy.rigid)
                 for (const auto& d : copy.bondDipoles)
                   if ((copy.definedAtoms[d.B].first.position - copy.definedAtoms[d.A].first.position).length_squared() == 0.0)
                     throw std::invalid_argument("Coincident BondDipoles endpoints");
               return copy;
             },
             nanobind::arg("bonds"), "Return a copy with the given bond dipoles for building a new system.")
        .def_static(
            "from_file",
            [](const ForceField& force_field, const std::string& file_name, std::optional<std::string> component_name,
               const MCMoveProbabilities& particle_probabilities, Component::Type type,
               std::optional<double> fugacity_coefficient, bool thermodynamic_integration,
               std::size_t number_of_blocks, std::size_t number_of_lambda_bins)
            {
              requireComponentMoves(particle_probabilities);
              if (number_of_blocks == 0) throw std::invalid_argument("Component: number_of_blocks must be positive");
              // (a lambda grid of no points has no first bin, and one of a single point no spacing)
              if (number_of_lambda_bins < 2)
                throw std::invalid_argument("Component: number_of_lambda_bins must be at least 2");
              // The coefficient was checked where a component is built from its atoms, but not here: a negative
              // one, zero or a value that is not finite went into the fugacity of the reservoir as it was.
              if (fugacity_coefficient.has_value() &&
                  (!isFiniteValue(*fugacity_coefficient) || !(*fugacity_coefficient > 0.0)))
              {
                throw std::invalid_argument(
                    "Component: fugacity_coefficient must be positive (None for the equation of state)");
              }
              const std::string name = component_name.value_or(std::filesystem::path(file_name).stem().string());
              try
              {
                // the index of the component is that of its place in the system, which the system gives its atoms
                return Component(type, 0, force_field, name, file_name, number_of_blocks, number_of_lambda_bins,
                                 particle_probabilities, fugacity_coefficient, thermodynamic_integration);
              }
              catch (const nlohmann::json::exception& error)
              {
                throw std::invalid_argument(std::format("Component: file '{}': {}", file_name, error.what()));
              }
              catch (const std::runtime_error& error)
              {
                throw std::invalid_argument(error.what());
              }
            },
            nanobind::arg("force_field"), nanobind::arg("file_name"), nanobind::arg("component_name") = nanobind::none(),
            nanobind::arg("particle_probabilities") = MCMoveProbabilities(),
            nanobind::arg("type") = Component::Type::Adsorbate,
            nanobind::arg("fugacity_coefficient") = nanobind::none(),
            nanobind::arg("thermodynamic_integration") = false, nanobind::arg("number_of_blocks") = 5,
            nanobind::arg("number_of_lambda_bins") = 41,
            "Reads a component from a molecule file (JSON), as the command-line program reads the molecule of a "
            "component of 'simulation.json': the extension '.json' may be left out, and a file that is not found is "
            "looked for in the directory of RASPA_DIR. The pseudo-atoms of the molecule have to be those of the "
            "force field. 'component_name' is the name of the file without it.")
        .def("__init__",
             [](Component* component, const ForceField& force_field, std::string component_name,
                double critical_temperature, double critical_pressure, double acentric_factor,
                std::vector<Atom> defined_atoms, const ConnectivityTable& connectivity_table,
                const Potentials::IntraMolecularPotentials& intra_molecular_potentials, std::size_t number_of_blocks,
                std::size_t number_of_lambda_bins, const MCMoveProbabilities& particle_probabilities,
                std::optional<double> fugacity_coefficient, bool thermodynamic_integration,
                std::vector<double4> blocking_pockets, std::vector<std::vector<std::size_t>> rigid_bodies,
                const std::vector<std::array<std::size_t, 4>>& chiral_centers,
                double intra_14_van_der_waals_scaling, double intra_14_charge_charge_scaling,
                const std::vector<std::vector<std::size_t>>& partial_reinsertion_fixed_atoms,
                const std::vector<std::vector<std::size_t>>& repeat_units,
                std::optional<std::array<std::size_t, 2>> end_to_end_atoms)
             {
               // a molecule without atoms has no centre of mass (the geometric centre divided zero by zero)
               if (defined_atoms.empty()) throw std::invalid_argument("Component: defined_atoms must not be empty");
               if (fugacity_coefficient.has_value() &&
                   (!isFiniteValue(*fugacity_coefficient) || !(*fugacity_coefficient > 0.0)))
               {
                 throw std::invalid_argument(
                     "Component: fugacity_coefficient must be positive (None for the equation of state)");
               }
               for (const Atom& atom : defined_atoms)
               {
                 if (static_cast<std::size_t>(atom.type) >= force_field.pseudoAtoms.size())
                 {
                   throw std::invalid_argument(std::format("Component: an atom has type {}, but the force field has "
                                                           "{} pseudo-atoms",
                                                           static_cast<std::size_t>(atom.type),
                                                           force_field.pseudoAtoms.size()));
                 }
               }
               requireComponentMoves(particle_probabilities);
               blocking_pockets = checkedBlockingPockets(std::move(blocking_pockets));
               if (number_of_blocks == 0) throw std::invalid_argument("Component: number_of_blocks must be positive");
               // (a lambda grid of no points has no first bin, and one of a single point no spacing)
               if (number_of_lambda_bins < 2)
                 throw std::invalid_argument("Component: number_of_lambda_bins must be at least 2");
               // The constants of the equation of state and the scalings of the 1-4 pairs are finite numbers.
               // (Critical constants that are not positive are taken: they are those of a component without an
               // equation of state, an ideal gas.)
               if (!isFiniteValue(critical_temperature) || !isFiniteValue(critical_pressure) ||
                   !isFiniteValue(acentric_factor))
               {
                 throw std::invalid_argument(
                     "Component: critical_temperature, critical_pressure and acentric_factor must be finite");
               }
               if (!isFiniteValue(intra_14_van_der_waals_scaling) || !isFiniteValue(intra_14_charge_charge_scaling))
               {
                 throw std::invalid_argument("Component: the scalings of the 1-4 pairs must be finite");
               }
               const ConnectivityTable connectivity = connectivityOfComponent(
                   defined_atoms.size(), connectivity_table, intra_molecular_potentials, rigid_bodies);
               try
               {
                 new (component)
                     Component(force_field, component_name, critical_temperature, critical_pressure, acentric_factor,
                               defined_atoms, connectivity, intra_molecular_potentials, number_of_blocks,
                               number_of_lambda_bins, particle_probabilities, fugacity_coefficient,
                               thermodynamic_integration, blocking_pockets, rigid_bodies,
                               intra_14_van_der_waals_scaling, intra_14_charge_charge_scaling);
               }
               catch (const std::runtime_error& error)
               {
                 throw std::invalid_argument(std::format("Component: {}", error.what()));
               }
               try
               {
                 describeFlexibleComponent(*component, chiral_centers, partial_reinsertion_fixed_atoms, repeat_units,
                                           end_to_end_atoms);
               }
               catch (...)
               {
                 component->~Component();
                 throw;
               }
             },
             nanobind::arg("force_field"), nanobind::arg("component_name"), nanobind::arg("critical_temperature"),
             nanobind::arg("critical_pressure"), nanobind::arg("acentric_factor"),
             nanobind::arg("defined_atoms") = std::vector<Atom>(),
             nanobind::arg("connectivity_table") = ConnectivityTable(),
             nanobind::arg("intra_molecular_potentials") = Potentials::IntraMolecularPotentials(),
             nanobind::arg("number_of_blocks") = 5, nanobind::arg("number_of_lambda_bins") = 41,
             nanobind::arg("particle_probabilities") = MCMoveProbabilities(),
             nanobind::arg("fugacity_coefficient") = nanobind::none(),
             nanobind::arg("thermodynamic_integration") = false,
             nanobind::arg("blocking_pockets") = std::vector<double4>(),
             nanobind::arg("rigid_bodies") = std::vector<std::vector<std::size_t>>(),
             nanobind::arg("chiral_centers") = std::vector<std::array<std::size_t, 4>>(),
             nanobind::arg("intra_14_van_der_waals_scaling") = 0.0,
             nanobind::arg("intra_14_charge_charge_scaling") = 0.0,
             nanobind::arg("partial_reinsertion_fixed_atoms") = std::vector<std::vector<std::size_t>>(),
             nanobind::arg("repeat_units") = std::vector<std::vector<std::size_t>>(),
             nanobind::arg("end_to_end_atoms") = nanobind::none())
        .def_ro("name", &Component::name)
        .def_ro("rigid", &Component::rigid, "Whether the molecule is a single rigid body.")
        .def_prop_ro(
            "number_of_blocks", [](const Component& c) { return c.numberOfBlocks(); },
            "The number of blocks the statistics of the component are kept in. A system sizes its components for "
            "its own.")
        .def_prop_ro(
            "rigid_bodies",
            [](const Component& c)
            {
              std::vector<std::vector<std::size_t>> bodies{};
              for (const Fragment& fragment : c.fragmentGraph.fragments)
              {
                if (fragment.isRigidBody()) bodies.push_back(fragment.atoms);
              }
              return bodies;
            },
            "The groups of atoms that move as one rigid unit.")
        .def_prop_ro(
            "chiral_centers", [](const Component& c) { return c.intraMolecularPotentials.chiralCenters; },
            "The chiral centers, with the handedness they have in the positions of the atoms.")
        .def_ro("partial_reinsertion_fixed_atoms", &Component::partialReinsertionFixedAtoms,
                "The sets of atoms that stay where they are in a partial reinsertion; the others are grown again.")
        .def_ro("repeat_units", &Component::repeatUnits,
                "The repeat units of a chain molecule, for the reptation move.")
        .def_ro("end_to_end_atoms", &Component::endToEndAtoms,
                "The two atoms whose distance is the end-to-end distance of the molecule.")
        .def("backbone_atoms", &Component::backboneAtoms,
             "The atoms on the shortest path of bonds between the end-to-end atoms.")
        .def_ro("intra_14_van_der_waals_scaling", &Component::intra14VanDerWaalsScaling)
        .def_ro("intra_14_charge_charge_scaling", &Component::intra14ChargeChargeScaling)
        .def_ro("connectivity_table", &Component::connectivityTable)
        .def_ro("intra_molecular_potentials", &Component::intraMolecularPotentials)
        .def_prop_rw(
          "lambda_histogram", [](Component& c) -> PropertyLambdaProbabilityHistogram& { return c.lambdaGC; },
          [](Component& c, const PropertyLambdaProbabilityHistogram& value)
          {
            // the moves and the drivers index the histogram by the lambda bins and the blocks of the component
            if (value.numberOfSamplePoints != c.lambdaGC.numberOfSamplePoints ||
                value.numberOfBlocks != c.lambdaGC.numberOfBlocks ||
                value.biasFactor.size() != value.numberOfSamplePoints ||
                value.histogram.size() != value.numberOfSamplePoints)
            {
              throw std::invalid_argument(std::format("lambda_histogram needs {} lambda bins and {} blocks, as the component",
                                                      c.lambdaGC.numberOfSamplePoints, c.lambdaGC.numberOfBlocks));
            }
            // What the histogram that is handed over holds is its bias, its visits and its statistics. The rest of
            // the struct is how this component is wired into its system, none of which Python can set on a
            // histogram: whether dU/dlambda is sampled (the 'thermodynamic_integration' of the component) and under
            // which group of the running energy, the bin the fractional molecule is at, and what the system derives
            // for this path (the energy of the isolated molecule, the lambda of each bin and whether the grid is one
            // of the Van der Waals coupling alone). The whole struct was assigned: a histogram made in Python
            // switched the thermodynamic integration off and gave up its group, and put the bookkeeping at bin 0
            // while the atoms of the fractional molecule stayed at their lambda, so that the bias and the acceptance
            // of the next lambda move were those of another bin; a histogram taken from another component brought
            // the wiring of that one. The number of bins is that of the component (checked above), so the bin and
            // the grid that are kept fit the histogram that is taken.
            const PropertyLambdaProbabilityHistogram wiring = c.lambdaGC;
            c.lambdaGC = value;
            c.lambdaGC.computeDUdlambda = wiring.computeDUdlambda;
            c.lambdaGC.dUdlambdaGroupId = wiring.dUdlambdaGroupId;
            c.lambdaGC.currentBin = wiring.currentBin;
            c.lambdaGC.isolatedMoleculeEnergy = wiring.isolatedMoleculeEnergy;
            c.lambdaGC.physicalLambda = wiring.physicalLambda;
            c.lambdaGC.vdwOnlyGrid = wiring.vdwOnlyGrid;
          },
          nanobind::rv_policy::reference_internal)
        .def_ro("mc_moves_probabilities", &Component::mc_moves_probabilities)
        .def_ro("mc_moves_statistics", &Component::mc_moves_statistics)
        .def_prop_rw(
            "blocking_pockets", [](const Component& c) { return c.blockingPockets; },
            [](Component& c, std::vector<double4> pockets)
            { c.blockingPockets = checkedBlockingPockets(std::move(pockets)); })
        // (the moves index the statistics by the block of the run: with fewer blocks than the component they wrote past
        // the end of them)
        .def_prop_rw(
            "average_rosenbluth_weights", [](Component& c) -> PropertyWidom& { return c.averageRosenbluthWeights; },
            [](Component& c, const PropertyWidom& value)
            {
              if (value.numberOfBlocks != c.numberOfBlocks())
                throw std::invalid_argument(
                    std::format("average_rosenbluth_weights needs {} blocks, as the component", c.numberOfBlocks()));
              c.averageRosenbluthWeights = value;
            },
            nanobind::rv_policy::reference_internal)
        .def_prop_rw(
            "average_gibbs_rosenbluth_weights",
            [](Component& c) -> PropertyGibbsWidom& { return c.averageGibbsRosenbluthWeights; },
            [](Component& c, const PropertyGibbsWidom& value)
            {
              if (value.numberOfBlocks != c.numberOfBlocks())
                throw std::invalid_argument(std::format(
                    "average_gibbs_rosenbluth_weights needs {} blocks, as the component", c.numberOfBlocks()));
              c.averageGibbsRosenbluthWeights = value;
            },
            nanobind::rv_policy::reference_internal)
        .def("print_status", &Component::printStatus)
        .def("__repr__", &Component::repr);

    // The settings below are those of the component a system is constructed with: the system keeps its own copy, so
    // a setting is made before the component is handed to it.
    component
        .def_rw("type", &Component::type, "Adsorbate or cation.")
        .def_prop_rw(
            "mol_fraction", [](const Component& c) { return c.molFraction; },
            [](Component& c, double fraction)
            {
              // (finite first, read off the bits: the comparison alone took an infinity, which the normalization of
              // the mole fractions of a system divides by itself, and with -ffast-math it says nothing of a NaN)
              if (!isFiniteValue(fraction) || !(fraction >= 0.0))
                throw std::invalid_argument("mol_fraction must be finite and can not be negative");
              if (fraction == c.molFraction) return;
              c.molFraction = fraction;
              // What an equation of state computed for the old mole fraction is taken away (a coefficient that was
              // given is kept): it is computed again for the system that is made of the component, or for the run
              // of the system that the component is of ('renewReservoir').
              if (!c.fugacityCoefficientGiven) c.fugacityCoefficient = std::nullopt;
              c.amountOfExcessMolecules = 0.0;
              c.excessReferenceVolume = 0.0;
              c.bulkFluidDensity = 0.0;
              c.compressibility = 0.0;
            },
            "The mole fraction of the component in the reservoir [-]. A driver normalizes the mole fractions of its "
            "systems. Setting another one takes away the fugacity coefficient that was computed for the old one: it "
            "is computed again for the run.")
        .def_prop_rw(
            "fugacity_coefficient", [](const Component& c) { return c.fugacityCoefficient; },
            [](Component& c, std::optional<double> coefficient)
            {
              // (not finite is refused as well: infinity is positive, and a comparison with a value that is
              // no number is not to be relied on in a build with fast floating-point arithmetic)
              if (coefficient.has_value() && (!isFiniteValue(*coefficient) || !(*coefficient > 0.0)))
              {
                throw std::invalid_argument("fugacity_coefficient must be positive (None for the equation of state)");
              }
              c.fugacityCoefficient = coefficient;
              c.fugacityCoefficientGiven = coefficient.has_value();
            },
            nanobind::for_setter(nanobind::arg("value").none()),
            "The fugacity coefficient [-]; None takes it from the equation of state.")
        .def_prop_rw(
            "ln_partition_function", [](const Component& c) { return c.lnPartitionFunction; },
            [](Component& c, double value)
            {
              // (it is added to the exponent of the acceptance of every reaction move of the component)
              if (!isFiniteValue(value)) throw std::invalid_argument("ln_partition_function must be finite");
              // a number that is given is not one of a species
              c.lnPartitionFunction = value;
              c.lnPartitionFunctionSpecies.reset();
              c.lnPartitionFunctionFromJANAF = false;
            },
            "The logarithm of the partition function of the isolated molecule, for the reaction moves.")
        .def(
            "set_ln_partition_function_species",
            [](Component& c, const std::string& species, PartitionFunction::Source database)
            {
              if (!PartitionFunction::contains(species, database))
              {
                throw std::invalid_argument(std::format("no thermochemical data for species '{}' in the database",
                                                        species));
              }
              c.lnPartitionFunctionSpecies = species;
              c.lnPartitionFunctionFromJANAF = database == PartitionFunction::Source::JANAF;
            },
            nanobind::arg("species"), nanobind::arg("database") = PartitionFunction::Source::NASA,
            "Takes the partition function from the thermochemical data of a species, at the temperature of the "
            "system the component is given to.")
        .def_ro("ln_partition_function_species", &Component::lnPartitionFunctionSpecies)
        .def_ro("critical_temperature", &Component::criticalTemperature, "[K]")
        .def_ro("critical_pressure", &Component::criticalPressure, "[Pa]")
        .def_ro("acentric_factor", &Component::acentricFactor, "[-]")
        .def_ro("net_charge", &Component::netCharge, "[e]")
        .def_ro("swappable", &Component::swappable, "Whether a move of a system inserts or deletes the component.")
        .def_prop_rw(
            "starting_bead", [](const Component& c) { return c.startingBead; },
            [](Component& c, std::size_t bead)
            {
              if (bead >= c.definedAtoms.size()) throw std::invalid_argument("starting_bead is not an atom of the component");
              c.setStartingBead(bead);
            },
            "The atom the growth of the molecule starts from.")
        .def_prop_rw(
            "ideal_gas_rosenbluth_weight", [](const Component& c) { return c.idealGasRosenbluthWeight; },
            [](Component& c, std::optional<double> weight)
            {
              // (the moves take its logarithm and divide by it)
              if (weight.has_value() && (!isFiniteValue(*weight) || !(*weight > 0.0)))
              {
                throw std::invalid_argument("ideal_gas_rosenbluth_weight must be a finite positive number");
              }
              c.idealGasRosenbluthWeight = weight;
              // (a weight that is given is not one that was computed, see 'idealGasRosenbluthWeightEstimate': with the
              // record of an earlier run beside it, it was reported as that and dropped at another temperature)
              c.idealGasRosenbluthWeightEstimate.reset();
            },
            nanobind::for_setter(nanobind::arg("value").none()),
                "The Rosenbluth weight of the isolated molecule [-]; None computes it at the start of the run. That "
                "of a rigid molecule or a single atom is known, and another value is replaced with a warning.")
        .def_prop_rw(
            "ideal_gas_rosenbluth_weight_tolerance",
            [](const Component& c) { return c.idealGasRosenbluthWeightTolerance; },
            [](Component& c, std::optional<double> tolerance)
            {
              if (tolerance.has_value() && (!isFiniteValue(*tolerance) || !(*tolerance > 0.0)))
              {
                throw std::invalid_argument("ideal_gas_rosenbluth_weight_tolerance must be positive and finite");
              }
              c.idealGasRosenbluthWeightTolerance = tolerance;
            },
            nanobind::for_setter(nanobind::arg("value").none()),
            "The relative standard error to which a weight that is not given is computed [-].")
        .def_prop_rw(
            "constraint_tolerance", [](const Component& c) { return c.constraintTolerance; },
            [](Component& c, double tolerance)
            {
              if (!isFiniteValue(tolerance) || !(tolerance > 0.0))
                throw std::invalid_argument("constraint_tolerance must be positive and finite");
              c.constraintTolerance = tolerance;
            },
            "The relative error to which molecular dynamics restores a FIXED bond length (SHAKE/RATTLE) [-].")
        .def_prop_rw(
            "constraint_maximum_iterations", [](const Component& c) { return c.constraintMaximumIterations; },
            [](Component& c, std::size_t iterations)
            {
              if (iterations == 0) throw std::invalid_argument("constraint_maximum_iterations must be positive");
              c.constraintMaximumIterations = iterations;
            },
            "The iteration limit of SHAKE and of RATTLE per molecule and step.")
        .def_prop_ro(
            "distance_constraints",
            [](const Component& c)
            {
              std::vector<std::tuple<std::size_t, std::size_t, double>> constraints;
              for (const Component::DistanceConstraint& constraint : c.distanceConstraints)
                constraints.emplace_back(constraint.a, constraint.b, constraint.length);
              return constraints;
            },
            "The distance constraints (atom, atom, length [Å]) that molecular dynamics holds for the FIXED terms.")
        .def_prop_rw(
            "ideal_gas_energy",
            [](const Component& c) -> std::optional<double>
            {
              if (!c.idealGasEnergy.has_value()) return std::nullopt;
              return Units::EnergyToKelvin * *c.idealGasEnergy;
            },
            [](Component& c, std::optional<double> energy)
            {
              if (energy.has_value() && !isFiniteValue(*energy))
                throw std::invalid_argument("ideal_gas_energy must be finite (None to compute it)");
              c.idealGasEnergy = energy.has_value() ? std::optional<double>(Units::KelvinToEnergy * *energy) : std::nullopt;
            },
            nanobind::for_setter(nanobind::arg("value").none()),
            "The mean intramolecular energy of the isolated molecule [K], the reference of the enthalpy of adsorption.")
        .def_rw("pair_component", &Component::pairComponentId, nanobind::for_setter(nanobind::arg("value").none()),
                "The index of the partner component of the pair-swap moves.")
        .def_rw("maximum_pair_distance", &Component::maximumPairDistance,
                nanobind::for_setter(nanobind::arg("value").none()),
                "The largest separation of the pair of the pair-swap moves [Angstrom].")
        .def_rw("group_components", &Component::groupComponentIds,
                "The indices of the satellite components of the group-swap moves, one entry per molecule.")
        .def_rw("maximum_group_distance", &Component::maximumGroupDistance,
                nanobind::for_setter(nanobind::arg("value").none()),
                "The largest distance of a satellite from the central molecule of the group-swap moves [Angstrom].")
        .def_rw("tethered_proton_hop_sites", &Component::tetheredProtonHopSiteGroups,
                "The sites of the tethered proton-hop move: per tethering site a list of fractional positions.")
        .def_rw("identity_changes", &Component::identityChanges,
                "The indices of the components the identity-change move changes the component into.")
        .def_rw("identity_switches", &Component::identitySwitches,
                "The indices of the partner components of the identity-switch move.")
        .def_rw("gibbs_identity_changes", &Component::gibbsIdentityChanges,
                "The indices of the components the Gibbs identity-change move changes the component into.")
        .def_prop_ro(
            "lambda_gibbs_histogram", [](Component& c) -> PropertyLambdaProbabilityHistogram& { return c.lambdaGibbs; },
            nanobind::rv_policy::reference_internal)
        .def_prop_ro(
            "lambda_pair_swap_histogram",
            [](Component& c) -> PropertyLambdaProbabilityHistogram& { return c.lambdaPairSwap; },
            nanobind::rv_policy::reference_internal)
        .def_prop_ro(
            "lambda_group_swap_histogram",
            [](Component& c) -> PropertyLambdaProbabilityHistogram& { return c.lambdaGroupSwap; },
            nanobind::rv_policy::reference_internal);

    // The analyses of the molecules of the component. A driver creates them for its systems; the results are read
    // from 'property_molecule_properties', 'property_molecule_shape', 'property_molecule_backbone' and
    // 'property_end_to_end_acf' of a system.
    component
        .def_rw("molecule_properties_settings", &Component::moleculePropertiesSettings,
                nanobind::for_setter(nanobind::arg("value").none()),
                "Histograms of the bond lengths, bend angles, torsion angles and the end-to-end distance.")
        .def_rw("molecule_shape_settings", &Component::moleculeShapeSettings,
                nanobind::for_setter(nanobind::arg("value").none()),
                "The radius of gyration and the shape descriptors of the gyration tensor.")
        .def_rw("molecule_backbone_settings", &Component::moleculeBackboneSettings,
                nanobind::for_setter(nanobind::arg("value").none()),
                "The statistics of the backbone of a chain: internal distances, bond correlations, form factor.")
        .def_rw("end_to_end_acf_settings", &Component::endToEndACFSettings,
                nanobind::for_setter(nanobind::arg("value").none()),
                "The autocorrelation function of the end-to-end vector.");

    defineCount(component, "number_of_trial_molecules", &Component::numberOfTrialMolecules,
                "The number of complete trial molecules of the multiple-try moves.");
    defineCount(component, "pivot_cbmc_number_of_trial_angles", &Component::pivotCBMCNumberOfTrialAngles,
                "The number of trial angles of the configurational-bias pivot move.");
    component.def_prop_rw(
        "crankshaft_max_segment_size", [](const Component& c) { return c.crankshaftMaxSegmentSize; },
        [](Component& c, std::size_t value)
        {
          if (value == 0) throw std::invalid_argument("crankshaft_max_segment_size must be at least 1");
          c.crankshaftMaxSegmentSize = value;
          // the segments are worked out once, for the length they were asked for: a new length had no effect on a
          // component whose segments were there
          c.crankshaftUnitsCache.reset();
        },
        "The largest number of atoms in the rotated segment of the crankshaft move.");
    defineFraction(component, "pivot_randomization_fraction", &Component::pivotRandomizationFraction,
                   "The fraction of pivot attempts that draw the angle from the full circle.");
    defineFraction(component, "pivot_cbmc_randomization_fraction", &Component::pivotCBMCRandomizationFraction,
                   "The fraction of configurational-bias pivot attempts that draw the trial angles from the full circle.");
    defineFraction(component, "crankshaft_randomization_fraction", &Component::crankshaftRandomizationFraction,
                   "The fraction of crankshaft attempts that draw the angle from the full circle.");
    defineFraction(component, "concerted_rotation_randomization_fraction",
                   &Component::concertedRotationRandomizationFraction,
                   "The fraction of concerted-rotation attempts that draw the driver angle from the full circle.");
    defineFraction(component, "bead_flip_randomization_fraction", &Component::beadFlipRandomizationFraction,
                   "The fraction of bead-flip attempts that randomize the rotation completely.");

    nanobind::class_<LoadingData>(m, "LoadingData")
        .def(nanobind::init<std::size_t>(), nanobind::arg("number_of_components"))
        .def_ro("number_of_molecules", &LoadingData::numberOfMolecules)
        .def_ro("number_densities", &LoadingData::numberDensities)
        .def_ro("inverse_number_densities", &LoadingData::inverseNumberDensities);

    nanobind::class_<SampleMovie>(m, "SampleMovie")
        .def(nanobind::init<std::size_t, std::size_t, bool, std::optional<std::string>>(), nanobind::arg("system_id"),
             nanobind::arg("sample_every"), nanobind::arg("restrict_to_box") = true,
             nanobind::arg("tag") = std::nullopt)
        // the movie is written under the index the system has in its driver: 'system_id' is not used
        .def(
            "__init__",
            [](SampleMovie* movie, std::size_t sample_every, bool restrict_to_box, std::optional<std::string> tag)
            {
              if (sample_every == 0) throw std::invalid_argument("SampleMovie: sample_every must be positive");
              new (movie) SampleMovie(0, sample_every, restrict_to_box, tag);
            },
            nanobind::arg("sample_every") = 1, nanobind::arg("restrict_to_box") = true,
            nanobind::arg("tag") = std::nullopt)
        .def_ro("sample_every", &SampleMovie::sampleEvery)
        .def_ro("restrict_to_box", &SampleMovie::restrictToBox)
        .def_ro("tag", &SampleMovie::tag);

    nanobind::class_<PropertyLoading>(m, "PropertyLoading")
        .def(nanobind::init<std::size_t, std::size_t>(), nanobind::arg("number_of_blocks"),
             nanobind::arg("number_of_components"))
        .def("result", &PropertyLoading::average)
        .def("average_loading_number_of_molecules", &PropertyLoading::averageLoadingNumberOfMolecules)
        .def("write_averages_statistics", &PropertyLoading::writeAveragesStatistics)
        .def("__repr__", &PropertyLoading::repr);

    nanobind::class_<EnergyDuDlambda>(m, "EnergyDuDlambda")
        .def_ro("energy", &EnergyDuDlambda::energy)
        .def_ro("dudlambda", &EnergyDuDlambda::dUdlambda);

    nanobind::class_<EnergyStatus>(m, "EnergyStatus")
        .def_rw("total_energy", &EnergyStatus::totalEnergy)
        // An energy status reaches Python through PropertyEnergy.result(), which hands it over in Kelvin; repr()
        // converts from internal units to Kelvin. Printing it converted twice (times 1.2027^2 instead of 1.2027):
        // the status is taken back to internal units for the print.
        .def("__repr__", [](const EnergyStatus& status) { return (Units::KelvinToEnergy * status).repr(); });

    nanobind::class_<PropertyEnergy>(m, "PropertyEnergy")
        // convert result to units of Kelvin
        .def("result", [](PropertyEnergy& p) { return Units::EnergyToKelvin * p.average(); })
        .def("__repr__", &PropertyEnergy::repr);

    nanobind::class_<PressureData>(m, "PressureData")
        .def(nanobind::init<>())
        .def_ro("total_pressure", &PressureData::totalPressure)
        .def_ro("excess_pressure", &PressureData::excessPressure)
        .def_ro("ideal_gas_pressure", &PressureData::idealGasPressure);

    nanobind::class_<PropertyPressure>(m, "PropertyPressure")
        .def("result", [](PropertyPressure& p) { return Units::PressureConversionFactor * p.average(); });
    //.def("__repr__", &Pressures::repr);

    nanobind::class_<AverageEnergyType>(m, "AverageEnergyType")
        .def(nanobind::init<double, double, double, double>(), nanobind::arg("total_energy") = 0.0,
             nanobind::arg("van_der_waals_energy") = 0.0, nanobind::arg("coulomb_energy") = 0.0,
             nanobind::arg("polarization_energy") = 0.0)
        .def_rw("total_energy", &AverageEnergyType::totalEnergy)
        .def_rw("van_der_waals_energy", &AverageEnergyType::VanDerWaalsEnergy)
        .def_rw("coulomb_energy", &AverageEnergyType::CoulombEnergy)
        .def_rw("polarization_energy", &AverageEnergyType::polarizationEnergy);

    nanobind::class_<PropertyDensityGrid> property_energy_grid(m, "PropertyDensityGrid");

    nanobind::enum_<PropertyDensityGrid::Normalization>(property_energy_grid, "Normalization",
                                                        nanobind::is_arithmetic())
        .value("MAX", PropertyDensityGrid::Normalization::Max)
        .value("NUMBER_DENSITY", PropertyDensityGrid::Normalization::NumberDensity);

    nanobind::enum_<PropertyDensityGrid::Binning>(property_energy_grid, "Binning", nanobind::is_arithmetic())
        .value("STANDARD", PropertyDensityGrid::Binning::Standard)
        .value("EQUITABLE", PropertyDensityGrid::Binning::Equitable);

    property_energy_grid.def(
        nanobind::init<std::size_t, std::size_t, int3, std::size_t, std::size_t, std::vector<std::size_t>,
                       PropertyDensityGrid::Normalization, PropertyDensityGrid::Binning>(),
        nanobind::arg("number_of_frameworks"), nanobind::arg("number_of_components"),
        nanobind::arg("number_of_grid_points"), nanobind::arg("sample_every"), nanobind::arg("write_every"),
        nanobind::arg("density_grid_pseudo_atoms_list"),
        nanobind::arg("normalization_type") = PropertyDensityGrid::Normalization::Max,
        nanobind::arg("binning_mode") = PropertyDensityGrid::Binning::Standard);
    // the system sizes the grid for its framework and components
    property_energy_grid.def(
        "__init__",
        [](PropertyDensityGrid* grid, int3 number_of_grid_points, std::size_t sample_every, std::size_t write_every,
           std::vector<std::size_t> density_grid_pseudo_atoms_list, PropertyDensityGrid::Normalization normalization,
           PropertyDensityGrid::Binning binning_mode)
        {
          if (sample_every == 0 || write_every == 0)
            throw std::invalid_argument("PropertyDensityGrid: sample_every and write_every must be positive");
          new (grid) PropertyDensityGrid(0, 0, number_of_grid_points, sample_every, write_every,
                                         density_grid_pseudo_atoms_list, normalization, binning_mode);
        },
        nanobind::arg("number_of_grid_points"), nanobind::arg("sample_every") = 10,
        nanobind::arg("write_every") = 5000,
        nanobind::arg("density_grid_pseudo_atoms_list") = std::vector<std::size_t>(),
        nanobind::arg("normalization_type") = PropertyDensityGrid::Normalization::Max,
        nanobind::arg("binning_mode") = PropertyDensityGrid::Binning::Standard);

    nanobind::class_<PropertyEnergyHistogram> energy_histogram(m, "PropertyEnergyHistogram");
    energy_histogram
      .def("__init__",
           [](PropertyEnergyHistogram* histogram, std::size_t number_of_blocks, std::size_t number_of_bins,
              std::pair<double, double> value_range, std::size_t sample_every, std::optional<std::size_t> write_every)
           {
             new (histogram) PropertyEnergyHistogram(number_of_blocks, number_of_bins,
                                                     finiteEnergyRange(value_range), sample_every, write_every);
           },
                 nanobind::arg("number_of_blocks"), 
                 nanobind::arg("number_of_bins"), 
                 nanobind::arg("value_range"),
                 nanobind::arg("sample_every"), 
                 nanobind::arg("write_every") = nanobind::none())
      // the system sizes the histogram for its blocks
      .def("__init__",
           [](PropertyEnergyHistogram* histogram, std::size_t number_of_bins, std::pair<double, double> value_range,
              std::size_t sample_every, std::optional<std::size_t> write_every)
           {
             if (sample_every == 0) throw std::invalid_argument("PropertyEnergyHistogram: sample_every must be positive");
             new (histogram)
                 PropertyEnergyHistogram(1, number_of_bins, finiteEnergyRange(value_range), sample_every, write_every);
           },
           nanobind::arg("number_of_bins"), nanobind::arg("value_range"), nanobind::arg("sample_every") = 1,
           nanobind::arg("write_every") = nanobind::none())
      // the bins are in Kelvin already (PropertyEnergyHistogram::bins): converting again scaled them twice
      .def("result", [](PropertyEnergyHistogram& p) { return p.result(); });

  nanobind::class_<PropertyNumberOfMoleculesHistogram>(m, "PropertyNumberOfMoleculesHistogram")
      .def(nanobind::init<std::size_t, std::pair<std::size_t, std::size_t>, std::size_t, std::optional<std::size_t>>(),
                 nanobind::arg("number_of_blocks"), 
                 nanobind::arg("value_range"),
                 nanobind::arg("sample_every"), 
                 nanobind::arg("write_every") = nanobind::none())
      // the system sizes the histogram for its blocks and components
      .def("__init__",
           [](PropertyNumberOfMoleculesHistogram* histogram, std::pair<std::size_t, std::size_t> value_range,
              std::size_t sample_every, std::optional<std::size_t> write_every)
           {
             if (sample_every == 0)
               throw std::invalid_argument("PropertyNumberOfMoleculesHistogram: sample_every must be positive");
             new (histogram) PropertyNumberOfMoleculesHistogram(1, value_range, sample_every, write_every);
           },
           nanobind::arg("value_range"), nanobind::arg("sample_every") = 1,
           nanobind::arg("write_every") = nanobind::none())
       .def("result", &PropertyNumberOfMoleculesHistogram::result);

  nanobind::class_<PropertyConventionalRadialDistributionFunction>(m, "PropertyConventionalRadialDistributionFunction")
       .def(nanobind::init<std::size_t, double, std::size_t, std::optional<std::size_t>>(),
                 nanobind::arg("number_of_bins"), 
                 nanobind::arg("range"),
                 nanobind::arg("sample_every"), 
                 nanobind::arg("write_every") = nanobind::none())
       .def("result", &PropertyConventionalRadialDistributionFunction::result);

  nanobind::class_<PropertyRadialDistributionFunction>(m, "PropertyRadialDistributionFunction")
       .def(nanobind::init<std::size_t, std::size_t, std::size_t, double, std::size_t, std::size_t>(),
            nanobind::arg("number_of_blocks"), 
            nanobind::arg("number_of_pseudo_atoms"),
            nanobind::arg("number_of_bins"), 
            nanobind::arg("range"),
            nanobind::arg("sample_every"), 
            nanobind::arg("write_every"))
       // the system sizes the histograms for its blocks and the pseudo-atoms of its force field
       .def("__init__",
            [](PropertyRadialDistributionFunction* rdf, std::size_t number_of_bins, double range,
               std::size_t sample_every, std::size_t write_every)
            {
              if (sample_every == 0 || write_every == 0)
                throw std::invalid_argument("PropertyRadialDistributionFunction: sample_every and write_every must "
                                            "be positive");
              new (rdf) PropertyRadialDistributionFunction(1, 0, number_of_bins, range, sample_every, write_every);
            },
            nanobind::arg("number_of_bins"), nanobind::arg("range"), nanobind::arg("sample_every") = 10,
            nanobind::arg("write_every") = 5000)
       .def("result", &PropertyRadialDistributionFunction::result, nanobind::arg("atom_type_a"),
            nanobind::arg("atom_type_b"),
            "g(r) of a pair of pseudo-atom types and its error, one value per bin of width range / number_of_bins.");


  nanobind::class_<MeanSquaredDisplacementData>(m, "MeanSquaredDisplacementData")
      .def_ro("time", &MeanSquaredDisplacementData::time)
      .def_ro("xyz", &MeanSquaredDisplacementData::xyz)
      .def_ro("x", &MeanSquaredDisplacementData::x)
      .def_ro("y", &MeanSquaredDisplacementData::y)
      .def_ro("z", &MeanSquaredDisplacementData::z)
      .def_ro("number_of_samples", &MeanSquaredDisplacementData::numberOfSamples);

  nanobind::class_<PropertyMeanSquaredDisplacement>(m, "PropertyMeanSquaredDisplacement")
       .def(nanobind::init<std::size_t, std::optional<std::size_t>, std::size_t>(),
            nanobind::arg("sample_every"), 
            nanobind::arg("write_every") = nanobind::none(),
            nanobind::arg("number_of_block_elements_msd") = 25)
       .def("result", &PropertyMeanSquaredDisplacement::result);

  nanobind::class_<VelocityAutoCorrelationFunctionData>(m, "VelocityAutoCorrelationFunctionData")
      .def_ro("time", &VelocityAutoCorrelationFunctionData::time)
      .def_ro("xyz", &VelocityAutoCorrelationFunctionData::xyz)
      .def_ro("x", &VelocityAutoCorrelationFunctionData::x)
      .def_ro("y", &VelocityAutoCorrelationFunctionData::y)
      .def_ro("z", &VelocityAutoCorrelationFunctionData::z)
      .def_ro("number_of_samples", &VelocityAutoCorrelationFunctionData::numberOfSamples);

  nanobind::class_<PropertyVelocityAutoCorrelationFunction>(m, "PropertyVelocityAutoCorrelationFunction")
       .def(nanobind::init<std::size_t, std::size_t, std::size_t, std::optional<std::size_t>>(),
            nanobind::arg("number_of_buffers_vacf"), 
            nanobind::arg("buffer_length_vacf"),
            nanobind::arg("sample_every"), 
            nanobind::arg("write_every") = nanobind::none())
       .def("result", &PropertyVelocityAutoCorrelationFunction::result);


  // The number of molecules per component over the cycles of all phases. The system sizes it for its components
  // (the number given here was never used), and the driver for its cycles when none are given.
  {
    auto construct = [](PropertyNumberOfMoleculesEvolution* property, std::size_t number_of_cycles,
                        std::optional<std::size_t> number_of_components, std::size_t sample_every,
                        std::optional<std::size_t> write_every)
    {
      if (sample_every == 0)
        throw std::invalid_argument("PropertyNumberOfMoleculesEvolution: sample_every must be positive");
      new (property) PropertyNumberOfMoleculesEvolution(number_of_cycles, number_of_components.value_or(0),
                                                        sample_every, write_every);
    };
    nanobind::class_<PropertyNumberOfMoleculesEvolution> evolution(m, "PropertyNumberOfMoleculesEvolution");
    // 'number_of_cycles' is the keyword of the 3.1.0 release
    for (const char* cycles : {"number_of_production_cycles", "number_of_cycles"})
    {
      evolution.def("__init__", construct, nanobind::arg(cycles),
                    nanobind::arg("number_of_components") = nanobind::none(), nanobind::arg("sample_every") = 1,
                    nanobind::arg("write_every") = nanobind::none());
    }
    evolution
        .def(
            "__init__",
            [construct](PropertyNumberOfMoleculesEvolution* property, std::size_t sample_every,
                        std::optional<std::size_t> write_every)
            { construct(property, 0, std::nullopt, sample_every, write_every); },
            nanobind::arg("sample_every") = 1, nanobind::arg("write_every") = nanobind::none())
        .def_ro("sample_every", &PropertyNumberOfMoleculesEvolution::sampleEvery)
        .def_ro("write_every", &PropertyNumberOfMoleculesEvolution::writeEvery)
        .def_ro("result", &PropertyNumberOfMoleculesEvolution::result);
  }

  nanobind::class_<PropertyVolumeEvolution> volumeEvolution(m, "PropertyVolumeEvolution");
  bindEvolutionConstructors<PropertyVolumeEvolution>(volumeEvolution);
  volumeEvolution.def_ro("result", &PropertyVolumeEvolution::result);

  nanobind::class_<RunningEnergy>(m, "RunningEnergy")
      .def("conserved_energy", &RunningEnergy::conservedEnergy)
      .def("potential_energy", &RunningEnergy::potentialEnergy)
      .def("kinetic_energy", &RunningEnergy::kineticEnergy)
      .def("translational_kinetic_energy", &RunningEnergy::translationalPartKineticEnergy)
      .def("rotational_kinetic_energy", &RunningEnergy::rotationalPartKineticEnergy)
      .def("thermostat_energy", &RunningEnergy::thermostatEnergy)
      .def("coulomb_energy", &RunningEnergy::CoulombEnergy)
      .def("van_der_waals_energy", &RunningEnergy::VanDerWaalsEnergy)
      .def_rw("molecule_molecule_vdw", &RunningEnergy::moleculeMoleculeVDW)
      .def_rw("framework_molecule_vdw", &RunningEnergy::frameworkMoleculeVDW)
      .def("__repr__", &RunningEnergy::repr);

  nanobind::enum_<MolecularDynamicsEnsemble>(m, "MolecularDynamicsEnsemble", nanobind::is_arithmetic())
      .value("NVE", MolecularDynamicsEnsemble::NVE)
      .value("NVT", MolecularDynamicsEnsemble::NVT)
      .value("NPT", MolecularDynamicsEnsemble::NPT)
      .value("NPTPR", MolecularDynamicsEnsemble::NPTPR)
      .value("MUVT", MolecularDynamicsEnsemble::MuVT)
      .value("MUPT", MolecularDynamicsEnsemble::MuPT)
      .value("MUPTPR", MolecularDynamicsEnsemble::MuPTPR);

  nanobind::enum_<BarostatCoupling>(m, "BarostatCoupling", nanobind::is_arithmetic())
      .value("MOLECULAR", BarostatCoupling::Molecular)
      .value("ATOMIC", BarostatCoupling::Atomic);

  nanobind::enum_<CellMinimizationType>(m, "CellType", nanobind::is_arithmetic())
      .value("FIXED", CellMinimizationType::Fixed)
      .value("ISOTROPIC", CellMinimizationType::Isotropic)
      .value("ANISOTROPIC", CellMinimizationType::Anisotropic)
      .value("MONOCLINIC", CellMinimizationType::Monoclinic)
      .value("REGULAR", CellMinimizationType::Regular)
      .value("REGULAR_UPPER_TRIANGLE", CellMinimizationType::RegularUpperTriangle)
      .value("MONOCLINIC_UPPER_TRIANGLE", CellMinimizationType::MonoclinicUpperTriangle);

  nanobind::enum_<MonoclinicAngleType>(m, "MonoclinicAngleType", nanobind::is_arithmetic())
      .value("ALPHA", MonoclinicAngleType::Alpha)
      .value("BETA", MonoclinicAngleType::Beta)
      .value("GAMMA", MonoclinicAngleType::Gamma);

  // The settings of a barostat, as Thermostat holds those of a thermostat: 'System.set_thermobarostat' builds the
  // barostat of the system from them, with the temperature, the pressure and the time step of the system.
  nanobind::class_<Thermobarostat>(m, "Thermobarostat")
      .def(
          "__init__",
          [](Thermobarostat* barostat, MolecularDynamicsEnsemble ensemble, std::size_t barostat_chain_length,
             std::size_t number_of_yoshida_suzuki_steps, double time_scale_parameter,
             std::size_t number_of_respa_steps, BarostatCoupling coupling, std::optional<CellMinimizationType> cell_type,
             MonoclinicAngleType monoclinic_angle)
          {
            const bool isotropic = molecularDynamicsUsesIsotropicBarostat(ensemble);
            const bool flexible = molecularDynamicsUsesFlexibleBarostat(ensemble);
            if (!isotropic && !flexible)
            {
              throw std::invalid_argument("Thermobarostat: the ensemble has no barostat (NPT, NPTPR, MUPT or MUPTPR)");
            }
            if (barostat_chain_length == 0 || number_of_respa_steps == 0 || number_of_yoshida_suzuki_steps == 0)
            {
              throw std::invalid_argument("Thermobarostat: the chain length and the numbers of steps must be positive");
            }
            // The factorizations that exist, as Thermostat has them: any other number was taken here, and failed
            // only where the system builds its barostat from these settings ('set_thermobarostat').
            if (number_of_yoshida_suzuki_steps != 1 && number_of_yoshida_suzuki_steps != 3 &&
                number_of_yoshida_suzuki_steps != 5 && number_of_yoshida_suzuki_steps != 7 &&
                number_of_yoshida_suzuki_steps != 9)
            {
              throw std::invalid_argument("Thermobarostat: number_of_yoshida_suzuki_steps must be 1, 3, 5, 7 or 9");
            }
            if (!isFiniteValue(time_scale_parameter) || !(time_scale_parameter > 0.0))
            {
              throw std::invalid_argument("Thermobarostat: time_scale_parameter must be positive and finite");
            }
            // an isotropic barostat scales the volume; a flexible one changes the cell, fully unless a type is given
            CellMinimizationType cellType = CellMinimizationType::Isotropic;
            if (flexible)
            {
              cellType = cell_type.value_or(CellMinimizationType::Regular);
              if (cellType == CellMinimizationType::Fixed) cellType = CellMinimizationType::Regular;
            }
            new (barostat) Thermobarostat();
            barostat->ensemble = ensemble;
            barostat->cellType = cellType;
            barostat->monoclinicAngle = monoclinic_angle;
            barostat->chainLength = barostat_chain_length;
            barostat->numberOfYoshidaSuzukiSteps = number_of_yoshida_suzuki_steps;
            barostat->timeScaleParameterBarostat = time_scale_parameter;
            barostat->numberOfRespaSteps = number_of_respa_steps;
            barostat->coupling = coupling;
          },
          nanobind::arg("ensemble"), nanobind::arg("barostat_chain_length") = 5,
          nanobind::arg("number_of_yoshida_suzuki_steps") = 5, nanobind::arg("time_scale_parameter") = 1.0,
          nanobind::arg("number_of_respa_steps") = 5, nanobind::arg("coupling") = BarostatCoupling::Molecular,
          nanobind::arg("cell_type") = nanobind::none(), nanobind::arg("monoclinic_angle") = MonoclinicAngleType::Beta)
      .def_ro("ensemble", &Thermobarostat::ensemble)
      .def_ro("cell_type", &Thermobarostat::cellType)
      .def_ro("coupling", &Thermobarostat::coupling)
      .def_ro("barostat_chain_length", &Thermobarostat::chainLength)
      .def_ro("number_of_yoshida_suzuki_steps", &Thermobarostat::numberOfYoshidaSuzukiSteps)
      .def_ro("number_of_respa_steps", &Thermobarostat::numberOfRespaSteps)
      .def_ro("time_scale_parameter", &Thermobarostat::timeScaleParameterBarostat);

  // A reaction of the reaction-ensemble moves: how many molecules of each component it takes and gives. It is
  // driven by one reaction move; without one it takes the reaction move of its system that has a probability.
  nanobind::class_<Reaction>(m, "Reaction")
      .def(
          "__init__",
          [](Reaction* reaction, std::vector<std::size_t> reactants, std::vector<std::size_t> products,
             std::optional<Move::Types> move, double maximum_lambda_change, double maximum_lambda_change_products,
             double lambda_switch_point)
          {
            if (move.has_value() && *move != Move::Types::ReactionCBMC && *move != Move::Types::ReactionCFCMC &&
                *move != Move::Types::ReactionCBCFCMC && *move != Move::Types::ReactionConventionalCFCMC &&
                *move != Move::Types::ReactionConventionalCBCFCMC)
            {
              throw std::invalid_argument("Reaction: the move is one of the reaction moves of Move.Types");
            }
            if (reactants.size() != products.size())
            {
              throw std::invalid_argument("Reaction: reactants and products have an entry for every component");
            }
            if (std::ranges::all_of(reactants, [](std::size_t n) { return n == 0; }) ||
                std::ranges::all_of(products, [](std::size_t n) { return n == 0; }))
            {
              throw std::invalid_argument("Reaction: a reaction takes at least one molecule and gives at least one");
            }
            // (finite first, read off the bits: with -ffast-math the comparisons say nothing of a NaN)
            if (!isFiniteValue(maximum_lambda_change) || !isFiniteValue(maximum_lambda_change_products) ||
                !isFiniteValue(lambda_switch_point) ||
                !(maximum_lambda_change > 0.0 && maximum_lambda_change <= 1.0) ||
                !(maximum_lambda_change_products > 0.0 && maximum_lambda_change_products <= 1.0) ||
                !(lambda_switch_point >= 0.0 && lambda_switch_point <= 1.0))
            {
              throw std::invalid_argument("Reaction: the maximum lambda changes are in (0, 1] and the switch point "
                                          "in [0, 1]");
            }
            new (reaction) Reaction(0, std::move(reactants), std::move(products));
            reaction->reactionMove = move.value_or(reactionMoveNotGiven);
            reaction->maximumLambdaChange = maximum_lambda_change;
            reaction->maximumLambdaChangeProducts = maximum_lambda_change_products;
            reaction->lambdaSwitchPoint = lambda_switch_point;
          },
          nanobind::arg("reactants"), nanobind::arg("products"), nanobind::arg("move") = nanobind::none(),
          nanobind::arg("maximum_lambda_change") = 0.3, nanobind::arg("maximum_lambda_change_products") = 0.3,
          nanobind::arg("lambda_switch_point") = 0.3,
          "The numbers of molecules of each component the reaction takes ('reactants') and gives ('products'), in "
          "the order of the components of the system.")
      .def_ro("id", &Reaction::id)
      .def_ro("reactants", &Reaction::reactantStoichiometry)
      .def_ro("products", &Reaction::productStoichiometry)
      .def_prop_ro(
          "move",
          [](const Reaction& reaction) -> std::optional<Move::Types>
          {
            if (reaction.reactionMove == reactionMoveNotGiven) return std::nullopt;
            return reaction.reactionMove;
          },
          "The reaction move that drives the reaction.")
      .def_ro("maximum_lambda_change", &Reaction::maximumLambdaChange)
      .def_ro("maximum_lambda_change_products", &Reaction::maximumLambdaChangeProducts)
      .def_ro("lambda_switch_point", &Reaction::lambdaSwitchPoint)
      .def_ro("current_lambda", &Reaction::currentLambda, "The coupling of the fractional molecules of the reaction.")
      .def_prop_ro(
          "lambda_histogram", [](Reaction& reaction) -> PropertyLambdaProbabilityHistogram& { return reaction.lambda; },
          nanobind::rv_policy::reference_internal,
          "The lambda histogram with the fractional molecules on the side of the reactants.")
      .def_prop_ro(
          "lambda_product_side_histogram",
          [](Reaction& reaction) -> PropertyLambdaProbabilityHistogram& { return reaction.lambdaProductSide; },
          nanobind::rv_policy::reference_internal,
          "The lambda histogram with the fractional molecules on the side of the products.")
      .def("__repr__", [](const Reaction& reaction)
           {
             if (reaction.reactionMove == reactionMoveNotGiven)
             {
               return std::format("Reaction(reactants={}, products={})", reaction.reactantStoichiometry,
                                  reaction.productStoichiometry);
             }
             return reaction.printStatus();
           });

  // A histogram of a property comes as the centers of its bins, the probability density, and the error of it.
  nanobind::class_<PropertyMoleculeProperties>(m, "PropertyMoleculeProperties")
      .def_ro("number_of_bonds", &PropertyMoleculeProperties::numberOfBondsPerComponent,
              "The number of bonds of a molecule, per component.")
      .def_ro("number_of_bends", &PropertyMoleculeProperties::numberOfBendsPerComponent)
      .def_ro("number_of_torsions", &PropertyMoleculeProperties::numberOfTorsionsPerComponent)
      .def(
          "bond_histogram",
          [](const PropertyMoleculeProperties& p, std::size_t component, std::size_t bond)
          {
            checkSampledComponent(p, component, "bond_histogram");
            if (bond >= p.numberOfBondsPerComponent[component]) throw nanobind::index_error("bond_histogram: no such bond");
            return p.result(p.bondHistogram, component, bond, p.deltaBondPerComponent[component], 0.0);
          },
          nanobind::arg("component"), nanobind::arg("bond"),
          "The histogram of the length of a bond of the component [Angstrom], by the index of its bond potential.")
      .def(
          "bend_histogram",
          [](const PropertyMoleculeProperties& p, std::size_t component, std::size_t bend)
          {
            checkSampledComponent(p, component, "bend_histogram");
            if (bend >= p.numberOfBendsPerComponent[component]) throw nanobind::index_error("bend_histogram: no such bend");
            return p.result(p.bendHistogram, component, bend, p.deltaBendPerComponent[component], 0.0);
          },
          nanobind::arg("component"), nanobind::arg("bend"), "The histogram of a bend angle [degrees].")
      .def(
          "torsion_histogram",
          [](const PropertyMoleculeProperties& p, std::size_t component, std::size_t torsion)
          {
            checkSampledComponent(p, component, "torsion_histogram");
            if (torsion >= p.numberOfTorsionsPerComponent[component])
            {
              throw nanobind::index_error("torsion_histogram: no such torsion");
            }
            return p.result(p.torsionHistogram, component, torsion, p.deltaTorsionPerComponent[component],
                            -0.5 * p.torsionRange);
          },
          nanobind::arg("component"), nanobind::arg("torsion"),
          "The histogram of a torsion angle, from -180 to 180 [degrees].")
      .def(
          "end_to_end_histogram",
          [](const PropertyMoleculeProperties& p, std::size_t component)
          {
            checkSampledComponent(p, component, "end_to_end_histogram");
            if (!p.endToEndAtomsPerComponent[component].has_value())
            {
              throw nanobind::index_error("end_to_end_histogram: the component has no end-to-end atoms");
            }
            return p.result(p.endToEndHistogram, component, 0, p.deltaEndToEndPerComponent[component], 0.0);
          },
          nanobind::arg("component"), "The histogram of the end-to-end distance [Angstrom].");

  nanobind::class_<PropertyMoleculeShape> moleculeShape(m, "PropertyMoleculeShape");
  nanobind::enum_<PropertyMoleculeShape::Moment>(moleculeShape, "Moment", nanobind::is_arithmetic())
      .value("RADIUS_OF_GYRATION", PropertyMoleculeShape::RadiusOfGyration)
      .value("RADIUS_OF_GYRATION_SQUARED", PropertyMoleculeShape::RadiusOfGyrationSquared)
      .value("RADIUS_OF_GYRATION_FOURTH", PropertyMoleculeShape::RadiusOfGyrationFourth)
      .value("LAMBDA_1", PropertyMoleculeShape::Lambda1)
      .value("LAMBDA_2", PropertyMoleculeShape::Lambda2)
      .value("LAMBDA_3", PropertyMoleculeShape::Lambda3)
      .value("ASPHERICITY", PropertyMoleculeShape::Asphericity)
      .value("ACYLINDRICITY", PropertyMoleculeShape::Acylindricity)
      .value("SHAPE_ANISOTROPY", PropertyMoleculeShape::ShapeAnisotropy)
      .value("SECOND_INVARIANT", PropertyMoleculeShape::SecondInvariant)
      .value("PROLATENESS", PropertyMoleculeShape::Prolateness)
      .value("INVERSE_HYDRODYNAMIC_RADIUS", PropertyMoleculeShape::InverseHydrodynamicRadius)
      .value("END_TO_END_SQUARED", PropertyMoleculeShape::EndToEndSquared)
      .value("TENSOR_XX", PropertyMoleculeShape::TensorXX)
      .value("TENSOR_YY", PropertyMoleculeShape::TensorYY)
      .value("TENSOR_ZZ", PropertyMoleculeShape::TensorZZ)
      .value("TENSOR_XY", PropertyMoleculeShape::TensorXY)
      .value("TENSOR_XZ", PropertyMoleculeShape::TensorXZ)
      .value("TENSOR_YZ", PropertyMoleculeShape::TensorYZ);
  moleculeShape
      .def(
          "result",
          [](const PropertyMoleculeShape& p, std::size_t component, PropertyMoleculeShape::Moment moment)
          {
            checkSampledComponent(p, component, "result");
            return p.momentStatistics(component, moment);
          },
          nanobind::arg("component"), nanobind::arg("moment"),
          "The average of a moment over the molecules of the component and its error: lengths in Angstrom, the "
          "eigenvalues of the gyration tensor, the asphericity and the acylindricity in Angstrom^2.")
      .def(
          "radius_of_gyration_histogram",
          [](const PropertyMoleculeShape& p, std::size_t component)
          {
            checkSampledComponent(p, component, "radius_of_gyration_histogram");
            return p.result(p.radiusOfGyrationHistogram, component, p.deltaRadiusOfGyrationPerComponent[component],
                            0.0);
          },
          nanobind::arg("component"), "The histogram of the radius of gyration [Angstrom].")
      .def(
          "shape_anisotropy_histogram",
          [](const PropertyMoleculeShape& p, std::size_t component)
          {
            checkSampledComponent(p, component, "shape_anisotropy_histogram");
            return p.result(p.shapeAnisotropyHistogram, component, p.deltaShapeAnisotropyPerComponent[component], 0.0);
          },
          nanobind::arg("component"), "The histogram of the relative shape anisotropy, from 0 to 1.")
      .def(
          "prolateness_histogram",
          [](const PropertyMoleculeShape& p, std::size_t component)
          {
            checkSampledComponent(p, component, "prolateness_histogram");
            return p.result(p.prolatenessHistogram, component, p.deltaProlatenessPerComponent[component],
                            p.prolatenessLowerLimit);
          },
          nanobind::arg("component"), "The histogram of the prolateness, from -1/4 to 2.");

  nanobind::class_<PropertyMoleculeBackbone> moleculeBackbone(m, "PropertyMoleculeBackbone");
  nanobind::enum_<PropertyMoleculeBackbone::Moment>(moleculeBackbone, "Moment", nanobind::is_arithmetic())
      .value("BOND_LENGTH", PropertyMoleculeBackbone::BondLength)
      .value("BOND_LENGTH_SQUARED", PropertyMoleculeBackbone::BondLengthSquared)
      .value("END_TO_END_SQUARED", PropertyMoleculeBackbone::EndToEndSquared)
      .value("PROJECTION", PropertyMoleculeBackbone::Projection)
      .value("RADIUS_OF_GYRATION_SQUARED", PropertyMoleculeBackbone::RadiusOfGyrationSquared);
  nanobind::class_<PropertyMoleculeBackbone::Averages>(moleculeBackbone, "Averages")
      .def_ro("internal_distance_squared", &PropertyMoleculeBackbone::Averages::internalDistanceSquared,
              "The mean squared distance of backbone beads k bonds apart [Angstrom^2], for k = 1, 2, ...")
      .def_ro("bond_correlation", &PropertyMoleculeBackbone::Averages::bondCorrelation,
              "The correlation of the directions of backbone bonds k bonds apart, for k = 0, 1, ...")
      .def_ro("form_factor", &PropertyMoleculeBackbone::Averages::formFactor,
              "The single-chain form factor at the wave vectors of 'wave_vectors'.");
  moleculeBackbone
      .def(
          "result",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "result");
            return p.overallAverages(component);
          },
          nanobind::arg("component"), "The averages over the molecules of the component and over the run.")
      .def(
          "moment",
          [](const PropertyMoleculeBackbone& p, std::size_t component, PropertyMoleculeBackbone::Moment moment)
          {
            checkSampledComponent(p, component, "moment");
            return p.statistics(component, [moment](const PropertyMoleculeBackbone::Averages& averages)
                                { return averages.moments[moment]; });
          },
          nanobind::arg("component"), nanobind::arg("moment"), "The average of a moment and its error.")
      .def(
          "persistence_length_from_projection",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "persistence_length_from_projection");
            return p.statistics(component, &PropertyMoleculeBackbone::persistenceLengthFromProjection);
          },
          nanobind::arg("component"),
          "The persistence length from the projection of the chain on its end bonds, and its error [Angstrom].")
      .def(
          "persistence_length_from_fit",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "persistence_length_from_fit");
            return p.statistics(component, &PropertyMoleculeBackbone::persistenceLengthFromFitEstimate);
          },
          nanobind::arg("component"),
          "The persistence length from the decay of the bond correlation, and its error [Angstrom].")
      .def(
          "flory_exponent",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "flory_exponent");
            return p.statistics(component, &PropertyMoleculeBackbone::floryExponentEstimate);
          },
          nanobind::arg("component"), "The Flory exponent from the internal distances, and its error.")
      .def(
          "wave_vectors",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "wave_vectors");
            return p.waveVectorsPerComponent[component];
          },
          nanobind::arg("component"), "The wave vectors of the form factor [1/Angstrom].")
      .def(
          "backbone",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "backbone");
            return p.backbonePerComponent[component];
          },
          nanobind::arg("component"), "The atoms of the backbone of the component.")
      .def(
          "contour_length",
          [](const PropertyMoleculeBackbone& p, std::size_t component)
          {
            checkSampledComponent(p, component, "contour_length");
            return p.contourLengthPerComponent[component];
          },
          nanobind::arg("component"), "The contour length of the backbone [Angstrom].");

  nanobind::class_<EndToEndAutoCorrelationFunctionData>(m, "EndToEndAutoCorrelationFunctionData")
      .def_ro("time", &EndToEndAutoCorrelationFunctionData::time, "The lag: picoseconds, or cycles for Monte Carlo.")
      .def_ro("acf", &EndToEndAutoCorrelationFunctionData::acf, "<R(0).R(t)> [Angstrom^2].")
      .def_ro("normalized", &EndToEndAutoCorrelationFunctionData::normalized, "<R(0).R(t)> / <R^2>.")
      .def_ro("number_of_samples", &EndToEndAutoCorrelationFunctionData::numberOfSamples)
      .def_ro("end_to_end_squared_acf", &EndToEndAutoCorrelationFunctionData::endToEndSquaredACF)
      .def_ro("radius_of_gyration_squared_acf", &EndToEndAutoCorrelationFunctionData::radiusOfGyrationSquaredACF);

  nanobind::class_<RelaxationTimeEstimates>(m, "RelaxationTimeEstimates")
      .def_ro("integrated", &RelaxationTimeEstimates::integrated)
      .def_ro("integrated_is_lower_bound", &RelaxationTimeEstimates::integratedIsLowerBound)
      .def_ro("one_over_e", &RelaxationTimeEstimates::oneOverE)
      .def_ro("exponential_fit", &RelaxationTimeEstimates::exponentialFit);

  nanobind::class_<ScalarRelaxation>(m, "ScalarRelaxation")
      .def_ro("available", &ScalarRelaxation::available)
      .def_ro("mean", &ScalarRelaxation::mean)
      .def_ro("variance", &ScalarRelaxation::variance)
      .def_ro("times", &ScalarRelaxation::times);

  nanobind::class_<EndToEndRelaxationTimes>(m, "EndToEndRelaxationTimes")
      .def_ro("mean_squared_end_to_end", &EndToEndRelaxationTimes::meanSquaredEndToEnd, "<R^2> [Angstrom^2].")
      .def_ro("longest_lag", &EndToEndRelaxationTimes::longestLag)
      .def_ro("integrated", &EndToEndRelaxationTimes::integrated, "The integral of the normalized function.")
      .def_ro("integrated_is_lower_bound", &EndToEndRelaxationTimes::integratedIsLowerBound)
      .def_ro("one_over_e", &EndToEndRelaxationTimes::oneOverE, "The lag at which the function has decayed to 1/e.")
      .def_ro("exponential_fit", &EndToEndRelaxationTimes::exponentialFit)
      .def_ro("end_to_end_squared", &EndToEndRelaxationTimes::endToEndSquared)
      .def_ro("radius_of_gyration_squared", &EndToEndRelaxationTimes::radiusOfGyrationSquared);

  nanobind::class_<PropertyEndToEndAutoCorrelationFunction>(m, "PropertyEndToEndAutoCorrelationFunction")
      .def("has_data", &PropertyEndToEndAutoCorrelationFunction::hasData, nanobind::arg("component"))
      .def(
          "result",
          [](const PropertyEndToEndAutoCorrelationFunction& p, std::size_t component)
          {
            if (!p.hasData(component)) return std::vector<EndToEndAutoCorrelationFunctionData>{};
            return p.result(component);
          },
          nanobind::arg("component"), "The autocorrelation function of the component, per lag.")
      .def(
          "relaxation_times",
          [](const PropertyEndToEndAutoCorrelationFunction& p, std::size_t component)
          {
            if (!p.hasData(component))
            {
              throw nanobind::index_error("relaxation_times: the component has no data");
            }
            return p.relaxationTimes(component);
          },
          nanobind::arg("component"), "The relaxation times of the end-to-end vector, in the unit of the lags.")
      .def_prop_ro("time_unit", &PropertyEndToEndAutoCorrelationFunction::timeUnit,
                   "The unit of the lags: 'ps' for molecular dynamics, 'cycles' for Monte Carlo.");

  // The elastic constants from the fluctuations of the stress, in molecular dynamics at constant volume and
  // temperature. The result is what the output file holds: the tensors in Voigt order and in GPa, and what follows
  // from them (compliance, moduli, Poisson ratios) when the stiffness can be inverted.
  nanobind::class_<PropertyElasticConstantsFluctuation>(m, "PropertyElasticConstantsFluctuation")
      .def(nanobind::init<std::size_t>(), nanobind::arg("number_of_blocks") = 5)
      .def(
          "result",
          [](const PropertyElasticConstantsFluctuation& p, double eigenvalue_tolerance)
          {
            return nanobind::module_::import_("json").attr("loads")(p.jsonAveragesStatistics(eigenvalue_tolerance).dump());
          },
          nanobind::arg("eigenvalue_tolerance") = 1.0e-8,
          "The averages as a dictionary: the stress, the Born, kinetic and fluctuation terms and the stiffness in "
          "Voigt order [GPa], with the moduli derived from them.")
      .def("write_averages_statistics", &PropertyElasticConstantsFluctuation::writeAveragesStatistics,
           nanobind::arg("eigenvalue_tolerance") = 1.0e-8);

  // the times a radical waits between reactions, of the polymerization driver
  nanobind::class_<PropertyRadicalWaitingTimes> radicalWaitingTimes(m, "PropertyRadicalWaitingTimes");
  nanobind::class_<PropertyRadicalWaitingTimes::Histogram>(radicalWaitingTimes, "Histogram")
      .def_ro("bins_per_decade", &PropertyRadicalWaitingTimes::Histogram::binsPerDecade)
      .def_ro("counts", &PropertyRadicalWaitingTimes::Histogram::counts)
      .def_ro("count", &PropertyRadicalWaitingTimes::Histogram::count)
      .def_ro("maximum", &PropertyRadicalWaitingTimes::Histogram::maximum)
      .def("mean", &PropertyRadicalWaitingTimes::Histogram::mean)
      .def("geometric_mean", &PropertyRadicalWaitingTimes::Histogram::geometricMean)
      .def("median", &PropertyRadicalWaitingTimes::Histogram::median)
      .def(
          "bin_edges",
          [](const PropertyRadicalWaitingTimes::Histogram& histogram)
          {
            std::vector<double> edges;
            for (std::size_t bin = 0; bin <= histogram.numberOfBins(); ++bin) edges.push_back(histogram.lowerEdge(bin));
            return edges;
          },
          "The edges of the bins [ps], logarithmically spaced.");
  radicalWaitingTimes
      .def(
          "__init__",
          [](PropertyRadicalWaitingTimes* property, std::size_t bins_per_decade, std::size_t write_every)
          {
            if (bins_per_decade == 0 || write_every == 0)
            {
              throw std::invalid_argument("PropertyRadicalWaitingTimes: bins_per_decade and write_every must be "
                                          "positive");
            }
            new (property) PropertyRadicalWaitingTimes(bins_per_decade, write_every);
          },
          nanobind::arg("bins_per_decade") = 10, nanobind::arg("write_every") = 5000)
      .def_ro("bins_per_decade", &PropertyRadicalWaitingTimes::binsPerDecade)
      .def_ro("write_every", &PropertyRadicalWaitingTimes::writeEvery)
      .def("closed", &PropertyRadicalWaitingTimes::closed, "The histogram of the intervals that a reaction ended.")
      .def_ro("by_reaction", &PropertyRadicalWaitingTimes::byReaction,
              "The histograms of the intervals, per reaction that ended them.");

  // the size and shape of the chains of the polymerization driver, per chain length
  nanobind::class_<PropertyPolymerChains>(m, "PropertyPolymerChains")
      .def(
          "__init__",
          [](PropertyPolymerChains* property, std::size_t sample_every, std::size_t write_every,
             const std::string& sampling, std::size_t lag_steps, std::size_t conversion_bins,
             std::size_t minimum_length, bool mass_weighted)
          {
            PropertyPolymerChains::Sampling mode{};
            if (sampling == "periodic")
            {
              mode = PropertyPolymerChains::Sampling::Periodic;
            }
            else if (sampling == "before_reaction")
            {
              mode = PropertyPolymerChains::Sampling::BeforeReaction;
            }
            else
            {
              throw std::invalid_argument("PropertyPolymerChains: sampling must be 'periodic' or 'before_reaction'");
            }
            new (property) PropertyPolymerChains(sample_every, write_every, mode, lag_steps, conversion_bins,
                                                 minimum_length, mass_weighted);
          },
          nanobind::arg("sample_every") = 1000, nanobind::arg("write_every") = 5000,
          nanobind::arg("sampling") = "periodic", nanobind::arg("lag_steps") = 0,
          nanobind::arg("conversion_bins") = 10, nanobind::arg("minimum_length") = 2,
          nanobind::arg("mass_weighted") = false)
      .def_ro("sample_every", &PropertyPolymerChains::sampleEvery)
      .def_ro("write_every", &PropertyPolymerChains::writeEvery)
      .def_prop_ro("sampling",
                   [](const PropertyPolymerChains& p)
                   {
                     return p.sampling == PropertyPolymerChains::Sampling::Periodic ? "periodic" : "before_reaction";
                   })
      .def_ro("lag_steps", &PropertyPolymerChains::lagSteps)
      .def_ro("conversion_bins", &PropertyPolymerChains::numberOfConversionBins)
      .def_ro("minimum_length", &PropertyPolymerChains::minimumLength)
      .def_ro("mass_weighted", &PropertyPolymerChains::massWeighted)
      .def_ro("sampling_events", &PropertyPolymerChains::numberOfSamplingEvents)
      .def_ro("skipped_ramping", &PropertyPolymerChains::skippedRamping)
      .def_ro("skipped_spanning", &PropertyPolymerChains::skippedSpanning)
      .def_prop_ro(
          "moments",
          [](const PropertyPolymerChains&)
          {
            return std::vector<std::string>(PropertyPolymerChains::momentNames.begin(),
                                            PropertyPolymerChains::momentNames.end());
          },
          "The names of the accumulated per-chain values, in the order of 'sum' and 'sumOfSquares'.")
      .def(
          "entries",
          [](const PropertyPolymerChains& p)
          {
            nanobind::list entries;
            for (const auto& [key, accumulator] : p.accumulators)
            {
              nanobind::dict entry;
              entry["length"] = key.length;
              entry["topology"] = std::string(PropertyPolymerChains::topologyName(key.topology));
              entry["living"] = key.living;
              entry["conversionBin"] = key.conversionBin;
              entry["count"] = accumulator.count;
              entry["sum"] = std::vector<double>(accumulator.sum.begin(), accumulator.sum.end());
              entry["sumOfSquares"] = std::vector<double>(accumulator.sumOfSquares.begin(), accumulator.sumOfSquares.end());
              entries.append(entry);
            }
            return entries;
          },
          "The raw sums per key (length, topology, living, conversion bin), as the 'entries' of the JSON output; "
          "combine runs with raspalib.polymer_chains.combine.");

  // writes the configuration as LAMMPS data files ('s<system>.data' and its tables) every 'sample_every' cycles
  nanobind::class_<WriteLammpsData>(m, "WriteLammpsData")
      .def(
          "__init__",
          [](WriteLammpsData* writer, std::optional<std::size_t> system_id, std::size_t sample_every)
          {
            if (sample_every == 0) throw std::invalid_argument("WriteLammpsData: sample_every must be positive");
            if (system_id.has_value())
            {
              new (writer) WriteLammpsData(*system_id, sample_every);
              return;
            }
            // the files are named when the driver gives the index of the system
            new (writer) WriteLammpsData();
            writer->sampleEvery = sample_every;
            writer->systemId = systemIdNotGiven;
          },
          nanobind::arg("system_id") = nanobind::none(), nanobind::arg("sample_every") = 10)
      .def_prop_ro(
          "system_id",
          [](const WriteLammpsData& writer) -> std::optional<std::size_t>
          {
            if (writer.systemId == systemIdNotGiven) return std::nullopt;
            return writer.systemId;
          },
          "The index in the names of the files; None until a driver gives the index of the system.")
      .def_ro("sample_every", &WriteLammpsData::sampleEvery);

  nanobind::class_<PropertyTemperature>(m, "PropertyTemperature")
      .def("result", [](const PropertyTemperature& p) { return p.average(); },
           "The average temperature and its error [K].");

  nanobind::class_<PropertySimulationBox>(m, "PropertySimulationBox")
      .def("result", [](const PropertySimulationBox& p) { return p.average(); },
           "The average simulation box and its error.");

  // the objects given to the setters of the properties of a system, per system (see 'attachGivenProperty')
  m.attr("_given_properties") = nanobind::module_::import_("weakref").attr("WeakKeyDictionary")();
  givenPropertiesTable = m.attr("_given_properties");
  copiesOfGivenProperties.clear();

  nanobind::class_<System> system(m, "System", nanobind::is_weak_referenceable());
  system
      .def("__init__",
           [](System* system, ForceField force_field, std::optional<SimulationBox> simulation_box,
              bool has_external_field, double external_temperature, std::optional<double> external_pressure,
              double helium_void_fraction, std::optional<Framework> framework_components,
              std::vector<Component> components, std::vector<std::vector<double3>> initial_positions,
              std::vector<std::size_t> initial_number_of_molecules, std::optional<std::size_t> blocks_given,
              MCMoveProbabilities system_probabilities, std::vector<Reaction> reactions)
           {
             // The number of blocks is that of the components when it is not given (they then have to agree), and
             // the components are sized for it when it is.
             if (blocks_given == 0uz) throw std::invalid_argument("System: number_of_blocks must be positive");
             // without a box or a framework the system had a cell of zero volume (every density divided by zero)
             if (!simulation_box.has_value() && !framework_components.has_value())
               throw std::invalid_argument("System: give a simulation_box or framework_components");
             if (simulation_box.has_value() &&
                 (!isFiniteValue(simulation_box->volume) || !(simulation_box->volume > 0.0)))
               throw std::invalid_argument("System: the simulation_box must have a positive, finite volume");
             // as the input reader: a reservoir of negative pressure has no fugacity the swap moves can take
             if (external_pressure.has_value() &&
                 (!isFiniteValue(external_pressure.value()) || !(external_pressure.value() >= 0.0)))
               throw std::invalid_argument("System: external_pressure must be finite and not negative");
             // (the excess molecules of every component are counted in this fraction of the box)
             if (!isFiniteValue(helium_void_fraction))
               throw std::invalid_argument("System: helium_void_fraction must be finite");
             std::size_t number_of_blocks = blocks_given.value_or(5);
             if (!blocks_given.has_value() && !components.empty())
             {
               number_of_blocks = components.front().numberOfBlocks();
               for (const Component& component : components)
               {
                 if (component.numberOfBlocks() != number_of_blocks)
                 {
                   throw std::invalid_argument("System: the components differ in their number of blocks: give "
                                               "'number_of_blocks' to the system");
                 }
               }
             }
             for (Component& component : components) component.setNumberOfBlocks(number_of_blocks);

             // (checked before the temperature is used below)
             if (!isFiniteValue(external_temperature) || !(external_temperature > 0.0))
               throw std::invalid_argument("System: external_temperature must be positive and finite");
             // the partition function of a species is that of the temperature of the system
             for (Component& component : components) component.updateLnPartitionFunction(external_temperature);

             new (system) System(force_field, simulation_box, has_external_field, external_temperature,
                                 external_pressure, helium_void_fraction, framework_components, components,
                                 initial_positions, initial_number_of_molecules, number_of_blocks,
                                 system_probabilities);
             try
             {
               setReactions(*system, std::move(reactions));
             }
             catch (const std::runtime_error& error)
             {
               system->~System();
               throw std::invalid_argument(std::format("System: {}", error.what()));
             }
             catch (...)
             {
               system->~System();
               throw;
             }
           },
           nanobind::arg("force_field"), nanobind::arg("simulation_box") = nanobind::none(),
           nanobind::arg("has_external_field") = false, nanobind::arg("external_temperature") = 298.0,
           nanobind::arg("external_pressure") = nanobind::none(), nanobind::arg("helium_void_fraction") = 1.0,
           nanobind::arg("framework_components") = nanobind::none(),
           nanobind::arg("components") = std::vector<Component>(),
           nanobind::arg("initial_positions") = std::vector<std::vector<double3>>(),
           nanobind::arg("initial_number_of_molecules") = std::vector<std::size_t>(),
           nanobind::arg("number_of_blocks") = nanobind::none(),
           nanobind::arg("system_probabilities") = MCMoveProbabilities(),
           nanobind::arg("reactions") = std::vector<Reaction>())
      .def_prop_ro("reactions",
                   [](nanobind::handle self)
                   {
                     // the live objects, each held by the parent
                     nanobind::list list;
                     for (Reaction& item : nanobind::cast<System&>(self).reactions.list)
                       list.append(nanobind::cast(&item, nanobind::rv_policy::reference_internal, self));
                     return list;
                   })
      .def_prop_ro(
          "number_of_blocks", [](const System& s) { return s.numberOfBlocks(); },
          "The number of blocks the averages of the system are kept in. A driver sizes its systems for its own.")
      .def_prop_ro(
          "mc_moves_probabilities",
          [](const System& s) { return SystemMoveProbabilities(s.mc_moves_probabilities); },
          "The probabilities of the moves of the system (volume, Gibbs volume, reactions), as they were given to "
          "the constructor. Read only: the moves are drawn through the tables of the components, which the "
          "constructor fills; a write is refused.")
      // (the member takes a pointer to an overlap flag, which was bound as a boolean that had to be given)
      .def("compute_total_energies", [](System& system) { return system.computeTotalEnergies(); },
           "The energies of the configuration as it is, in internal units of 10 J/mol.")
      .def("framework_mass", &System::frameworkMass)
      .def_ro("simulation_box", &System::simulationBox)
      .def_ro("input_pressure", &System::input_pressure)
      .def_prop_ro("has_bond_dipoles", &System::hasBondDipoles)
      .def_prop_ro("guest_bond_dipole_sites", [](System& value)
                   {
                     std::vector<BondDipoleSite> sites;
                     Interactions::BondDipoles::append(sites, value.components, value.spanOfMoleculeAtoms());
                     return pythonSites(sites);
                   },
                   "Snapshot of (guest A, guest B, midpoint in Angstrom, unscaled moment in Debye, scaling).")
      .def_prop_ro("framework_bond_dipole_sites", [](System& value)
                   {
                     std::vector<BondDipoleSite> sites;
                     if (value.framework)
                     {
                       sites = value.framework->bondDipoles;
                       Interactions::BondDipoles::appendMobile(sites, *value.framework, value.simulationBox,
                                                              value.spanOfFrameworkAtoms());
                     }
                     return pythonSites(sites);
                   },
                   "Snapshot of (host A, host B, midpoint in Angstrom, unscaled moment in Debye, scaling).")
      .def_prop_ro("components",
                   [](nanobind::handle self)
                   {
                     // the live objects, each held by the parent: a copied vector lost every change made through it
                     nanobind::list list;
                     for (Component& item : nanobind::cast<System&>(self).components)
                       list.append(nanobind::cast(&item, nanobind::rv_policy::reference_internal, self));
                     return list;
                   })
      .def_ro("number_of_molecules_per_component", &System::numberOfMoleculesPerComponent)
      .def_ro("mc_moves_statistics", &System::mc_moves_statistics)
      .def_ro("loadings", &System::loadings)
      .def_ro("average_loadings", &System::averageLoadings)
      .def_ro("average_energies", &System::averageEnergies)
      .def_ro("average_pressure", &System::averagePressure)
      .def_ro("thermostat", &System::thermostat)
      .def(
          "set_thermostat",
          [](System& system, const std::optional<Thermostat>& thermostat)
          {
            system.setThermostat(thermostat);
            // the ensemble says what the thermostat makes of it, as it does for an input file: constant energy
            // becomes constant temperature, and back when the thermostat is removed
            if (thermostat.has_value() && system.molecularDynamicsEnsemble == MolecularDynamicsEnsemble::NVE)
            {
              system.molecularDynamicsEnsemble = MolecularDynamicsEnsemble::NVT;
            }
            if (!thermostat.has_value() && system.molecularDynamicsEnsemble == MolecularDynamicsEnsemble::NVT)
            {
              system.molecularDynamicsEnsemble = MolecularDynamicsEnsemble::NVE;
            }
          },
          nanobind::arg("thermostat") = nanobind::none())
      .def_ro("property_density_grid", &System::propertyDensityGrid)
      .def_ro("average_energy_histogram", &System::averageEnergyHistogram)
      .def_ro("property_number_of_molecules_histogram", &System::averageNumberOfMoleculesHistogram)
      .def_ro("sample_pdb_movie", &System::samplePDBMovie)
      .def_ro("property_conventional_rdf", &System::propertyConventionalRadialDistributionFunction)
      .def_ro("property_msd", &System::propertyMSD)
      .def_ro("property_vacf", &System::propertyVACF)
      .def_ro("property_rdf", &System::propertyRadialDistributionFunction)
      .def_ro("property_number_of_molecules_evolution", &System::propertyNumberOfMoleculesEvolution)
      .def_ro("property_molecule_properties", &System::propertyMoleculeProperties,
              "The histograms of the molecules of the components that have 'molecule_properties_settings'.")
      .def_ro("property_molecule_shape", &System::propertyMoleculeShape)
      .def_ro("property_molecule_backbone", &System::propertyMoleculeBackbone)
      .def_ro("property_end_to_end_acf", &System::propertyEndToEndACF)
      .def_ro("property_elastic_constants_fluctuation", &System::propertyElasticConstantsFluctuation);
  // bound by hand for its 'sample_every', and registered like the setters of bindGivenProperty so that a driver
  // copies the sampled property back to the object that was given
  copiesOfGivenProperties.emplace_back("set_property_elastic_constants_fluctuation",
                                       &copyPropertyTo<&System::propertyElasticConstantsFluctuation>);
  system
      .def(
          "set_property_elastic_constants_fluctuation",
          [](nanobind::handle self, nanobind::handle given, std::size_t sample_every)
          {
            const char* name = "set_property_elastic_constants_fluctuation";
            System& system = nanobind::cast<System&>(self);
            const auto property = givenPropertyOrNone<&System::propertyElasticConstantsFluctuation>(given, name);
            if (!property.has_value())
            {
              system.propertyElasticConstantsFluctuation.reset();
              attachGivenProperty<&System::propertyElasticConstantsFluctuation>(self, name, given);
              return;
            }
            if (sample_every == 0) throw std::invalid_argument("sample_every must be positive");
            if (system.hasExternalField || system.forceField.computePolarization)
            {
              throw std::invalid_argument("the elastic constants from fluctuations do not support an external field "
                                          "or polarization");
            }
            // the blocks are those of the system, whatever the given property was made with (the sampling indexes
            // the blocks of the system)
            system.propertyElasticConstantsFluctuation =
                PropertyElasticConstantsFluctuation(system.averageEnergies.numberOfBlocks);
            system.elasticConstantsSampleEvery = sample_every;
            attachGivenProperty<&System::propertyElasticConstantsFluctuation>(self, name, given);
          },
          nanobind::arg("property") = nanobind::none(), nanobind::arg("sample_every") = 100,
          "Samples the elastic constants from the fluctuations of the stress, every 'sample_every' steps of "
          "molecular dynamics at constant volume and temperature.")
      .def_ro("property_radical_waiting_times", &System::propertyRadicalWaitingTimes)
      .def_ro("property_polymer_chains", &System::propertyPolymerChains)
      .def_ro("write_lammps_data", &System::writeLammpsData)
      .def_ro("property_volume_evolution", &System::propertyVolumeEvolution)
      .def_ro("property_conserved_energy_evolution", &System::propertyConservedEnergyEvolution)
      .def_ro("average_enthalpies_of_adsorption", &System::averageEnthalpiesOfAdsorption)
      .def_ro("average_partial_molar_properties", &System::averagePartialMolarProperties)
      // read only: the atoms are kept in step with their dynamics, molecules and groups
      .def_ro("atom_data", &System::atomData)
      .def_rw("translational_degrees_of_freedom", &System::translationalDegreesOfFreedom)
      .def_rw("rotational_degrees_of_freedom", &System::rotationalDegreesOfFreedom)
      .def_prop_rw(
          "time_step", [](const System& system) { return system.timeStep; },
          [](System& system, double dt) { system.setTimeStep(dt); },
          "The MD time step [ps]; set, it is also that of the thermostat, the barostat and the correlation functions.")
      .def("write_mc_move_statistics", &System::writeMCMoveStatistics)
      .def_ro("temperature", &System::temperature, "The external temperature [K].")
      .def_prop_rw(
          "external_pressure_diagonal", [](const System& s) { return s.input_pressureTensorDiagonal; },
          [](System& s, double3 pressure)
          {
            if (!isFiniteValue(pressure.x) || !isFiniteValue(pressure.y) || !isFiniteValue(pressure.z))
            {
              throw std::invalid_argument("System.external_pressure_diagonal: the pressures must be finite");
            }
            // A negative hydrostatic pressure has no reservoir: the fugacities of the components that are
            // exchanged with one would be negative. The input reader refuses it; here it went through, and the
            // coefficients of the old pressure stayed with it.
            if (pressure.x == pressure.y && pressure.y == pressure.z && pressure.x < 0.0 &&
                std::ranges::any_of(s.components, [](const Component& component) { return component.swappable; }))
            {
              throw std::invalid_argument(
                  "System.external_pressure_diagonal: the hydrostatic pressure must not be negative with "
                  "components that are exchanged with a reservoir");
            }
            s.input_pressureTensorDiagonal = pressure;
            s.pressureTensorDiagonal = pressure / Units::PressureConversionFactor;
            // three equal entries are the hydrostatic pressure of the system, which the volume moves take from
            // its scalar pressure: left where it was, the moves weighed their boxes with the old one
            if (pressure.x == pressure.y && pressure.y == pressure.z)
            {
              s.input_pressure = pressure.x;
              s.pressure = pressure.x / Units::PressureConversionFactor;
              // what follows the pressure follows it here too: the barostat's set point, and (for a pressure
              // an equation of state takes) the fugacity coefficients and excess molecules of the fluid
              if (s.thermobarostat.has_value()) s.thermobarostat->pressure = s.pressure;
              if (pressure.x >= 0.0)
              {
                // (the mole fractions add up to one in the mixing rules, and those of live components may not)
                s.rescaleMolarFractions();
                // (a coefficient that was computed, not given, is computed again)
                for (Component& component : s.components)
                {
                  if (!component.fugacityCoefficientGiven) component.fugacityCoefficient = std::nullopt;
                }
                s.equationOfState = EquationOfState(EquationOfState::Type::PengRobinson,
                                                    EquationOfState::MixingRules::VanDerWaals, s.temperature,
                                                    s.input_pressure, s.simulationBox, s.heliumVoidFraction,
                                                    s.components);
                // (the excess molecules are those of the box as it is, which a run may have changed)
                s.averageLoadings.excessReferenceVolume = s.simulationBox.volume;
              }
            }
          },
          "The external pressure along x, y and z [Pa], for the volume moves. Three equal values are the hydrostatic "
          "pressure of the system and replace it.")
      .def_rw("molecular_dynamics_ensemble", &System::molecularDynamicsEnsemble,
              "The ensemble of molecular dynamics. 'set_thermobarostat' sets it to that of the barostat.")
      .def_ro("thermobarostat", &System::thermobarostat)
      .def("set_thermobarostat", &System::setThermobarostat, nanobind::arg("thermobarostat") = nanobind::none(),
           "Builds the barostat of the system from the given settings, with the temperature, the pressure and the "
           "time step the system has at this moment; None removes it. The ensembles with a barostat are "
           "thermostatted as well: see 'set_thermostat'.")
      .def_prop_rw(
          "number_of_hybrid_mc_steps", [](const System& s) { return s.numberOfHybridMCSteps; },
          [](System& s, std::size_t steps)
          {
            if (steps == 0) throw std::invalid_argument("number_of_hybrid_mc_steps must be at least 1");
            s.numberOfHybridMCSteps = steps;
          },
          "The number of molecular-dynamics steps of a hybrid Monte Carlo move.")
      .def_ro("average_temperature", &System::averageTemperature)
      .def_ro("average_translational_temperature", &System::averageTranslationalTemperature)
      .def_ro("average_rotational_temperature", &System::averageRotationalTemperature)
      .def_ro("average_simulation_box", &System::averageSimulationBox)
      .def("__repr__", &System::repr);

  // the setters of the properties: the system builds its own from the settings of the one given, and the given one
  // holds the results when a driver returns
  bindGivenProperty<&System::propertyDensityGrid>(system, "set_property_density_grid",
                                                  &System::setPropertyDensityGrid);
  bindGivenProperty<&System::averageEnergyHistogram>(system, "set_average_energy_histogram",
                                                     &System::setAverageEnergyHistogram);
  bindGivenProperty<&System::averageNumberOfMoleculesHistogram>(system, "set_number_of_molecules_histogram",
                                                                &System::setNumberOfMoleculesHistogram);
  bindGivenProperty<&System::samplePDBMovie>(system, "set_sample_pdb_movie", &System::setSamplePDBMovie);
  bindGivenProperty<&System::propertyConventionalRadialDistributionFunction>(
      system, "set_property_conventional_rdf", &System::setPropertyConventionalRDF);
  bindGivenProperty<&System::propertyMSD>(system, "set_property_msd", &System::setPropertyMSD);
  bindGivenProperty<&System::propertyVACF>(system, "set_property_vacf", &System::setPropertyVACF);
  bindGivenProperty<&System::propertyRadialDistributionFunction>(system, "set_property_rdf",
                                                                 &System::setPropertyRDF);
  bindGivenProperty<&System::propertyNumberOfMoleculesEvolution>(system, "set_property_number_of_molecules_evolution",
                                                                 &System::setPropertyNumberOfMoleculesEvolution);
  bindGivenProperty<&System::propertyVolumeEvolution>(system, "set_property_volume_evolution",
                                                      &System::setPropertyVolumeEvolution);
  bindGivenProperty<&System::propertyConservedEnergyEvolution>(system, "set_property_conserved_energy_evolution",
                                                               &System::setPropertyConservedEnergyEvolution);
  bindGivenProperty<&System::propertyRadicalWaitingTimes>(system, "set_property_radical_waiting_times",
                                                          &System::setPropertyRadicalWaitingTimes);
  bindGivenProperty<&System::propertyPolymerChains>(system, "set_property_polymer_chains",
                                                    &System::setPropertyPolymerChains);
  bindGivenProperty<&System::writeLammpsData>(
      system, "set_write_lammps_data",
      [](System& s, const std::optional<WriteLammpsData>& writer) { s.writeLammpsData = writer; });

  // The thread pool is one for the process. It is started once: a later call with another number of threads keeps
  // the threads that are running, and one thread switches to serial work.
  m.def(
      "set_number_of_threads",
      [](std::size_t number_of_threads)
      {
        if (number_of_threads == 0) throw std::invalid_argument("set_number_of_threads: at least one thread");
        auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type>::instance();
        pool.init(number_of_threads, number_of_threads > 1 ? ThreadPool::ThreadingType::ThreadPool
                                                           : ThreadPool::ThreadingType::Serial);
      },
      nanobind::arg("number_of_threads"),
      "Sets the number of threads of the thread pool of the process, as 'NumberOfThreads' does for the "
      "command-line program.");
  m.def(
      "number_of_threads",
      []() -> std::size_t
      {
        auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type>::instance();
        // the calling thread works too
        return pool.getThreadingType() == ThreadPool::ThreadingType::ThreadPool ? pool.getThreadCount() + 1 : 1;
      },
      "The number of threads the thread pool works with.");

  bindDriver<MonteCarlo>(m, "MonteCarlo");
  bindDriver<MolecularDynamics>(m, "MolecularDynamics");

  nanobind::class_<PropertyConservedEnergyEvolution> conservedEnergyEvolution(m, "PropertyConservedEnergyEvolution");
  bindEvolutionConstructors<PropertyConservedEnergyEvolution>(conservedEnergyEvolution);
  conservedEnergyEvolution
      // the running energies as they are, in internal units like every RunningEnergy (System.compute_total_energies);
      // their __repr__ prints Kelvin (multiplying here as well printed EnergyToKelvin squared)
      .def("result", &PropertyConservedEnergyEvolution::result);

  nanobind::class_<Thermostat>(m, "Thermostat")
      .def(nanobind::init<std::size_t, std::size_t, double>(),
            nanobind::arg("thermostat_chain_length") = 5, 
            nanobind::arg("number_of_yoshida_suzuki_steps") = 5,
            nanobind::arg("time_scale_parameter") = 0.15)
      .def_prop_rw(
          "langevin", [](const Thermostat& t) { return t.isLangevin(); },
          [](Thermostat& t, bool langevin)
          { t.type = langevin ? Thermostat::Type::Langevin : Thermostat::Type::NoseHoover; },
          "Whether the temperature is held by a Langevin thermostat (friction and random kicks) instead of the "
          "Nose-Hoover chain.")
      .def_prop_rw(
          "langevin_friction", [](const Thermostat& t) { return t.langevinFriction; },
          [](Thermostat& t, double friction)
          {
            if (!isFiniteValue(friction) || !(friction > 0.0))
              throw std::invalid_argument("langevin_friction must be positive and finite");
            t.langevinFriction = friction;
          },
          "The friction coefficient of the Langevin thermostat [1/ps].");

  nanobind::class_<EnthalpyOfAdsorptionData>(m, "EnthalpyOfAdsorptionData")
      .def(nanobind::init<std::size_t>(), nanobind::arg("number_of_components"))
      .def_ro("values", &EnthalpyOfAdsorptionData::values)
      .def("__getitem__",
           [](const EnthalpyOfAdsorptionData& data, std::ptrdiff_t index)
           {
             // a Python sequence ends with an IndexError (iteration stops on it), not past the end of the values, and
             // a negative index counts from the end
             const std::ptrdiff_t size = static_cast<std::ptrdiff_t>(data.values.size());
             if (index < 0) index += size;
             if (index < 0 || index >= size) throw nanobind::index_error();
             return data.values[static_cast<std::size_t>(index)];
           })
      .def("__len__", [](const EnthalpyOfAdsorptionData& data) { return data.values.size(); });

  nanobind::class_<PropertyEnthalpy>(m, "PropertyEnthalpy")
      .def(nanobind::init<std::size_t, std::size_t>(),
            nanobind::arg("number_of_blocks"), 
            nanobind::arg("number_of_components"))
      // 'ideal_gas_energies': the average intramolecular energy of an isolated molecule of each swappable component
      // [K], subtracted as in the output file (needed for flexible molecules); the list is empty where the
      // enthalpy is undefined
      .def("result",
           [](const PropertyEnthalpy& p, const std::vector<double>& idealGasEnergies)
           {
             std::vector<double> internal(idealGasEnergies);
             for (double& energy : internal) energy *= Units::KelvinToEnergy;
             return Units::EnergyToKelvin * p.result(internal);
           },
           nanobind::arg("ideal_gas_energies") = std::vector<double>());

  nanobind::class_<PartialMolarPropertiesData>(m, "PartialMolarPropertiesData")
      .def(nanobind::init<std::size_t>(),
            nanobind::arg("number_of_components"))
      .def_ro("partial_molar_energy", &PartialMolarPropertiesData::partialMolarEnergy)
      .def_ro("partial_molar_volume", &PartialMolarPropertiesData::partialMolarVolume)
      .def_ro("defined", &PartialMolarPropertiesData::defined,
              "False when no block has a particle-number covariance that can be inverted: there are no partial molar "
              "properties then.");

  nanobind::class_<PropertyPartialMolarProperties>(m, "PropertyPartialMolarProperties")
      .def(nanobind::init<std::size_t, std::size_t>(),
            nanobind::arg("number_of_blocks"),
            nanobind::arg("number_of_components"))
      .def_ro("variable_volume", &PropertyPartialMolarProperties::variableVolume,
              "Whether the volume fluctuates. A fixed volume has no partial molar volume.")
      // Convert the partial molar energies to units of Kelvin. What is not defined is an empty list, as for the
      // enthalpy of adsorption (null in the output file): the zeros that an average starts from passed for the
      // properties of an ideal gas, and the rounding of a fixed volume for a partial molar volume.
      .def("average_properties",
           [](const PropertyPartialMolarProperties& p)
           {
             auto [average, error] = p.average();
             if (!average.defined)
             {
               average.partialMolarEnergy.clear();
               error.partialMolarEnergy.clear();
             }
             if (!average.defined || !p.variableVolume)
             {
               average.partialMolarVolume.clear();
               error.partialMolarVolume.clear();
             }
             error.defined = average.defined;
             for (double& value : average.partialMolarEnergy) value *= Units::EnergyToKelvin;
             for (double& value : error.partialMolarEnergy) value *= Units::EnergyToKelvin;
             return std::pair{average, error};
           });
}
