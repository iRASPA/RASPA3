module;

module input_reader;

import std;

import finite_value;

import int3;
import uint3;
import stringutils;
import json;
import system;
import mbx_input;
import interpolation_energy_grid;
import atom;
import pseudo_atom;
import framework;
import component;
import equation_of_states;
import blocking_pockets;
import simulationbox;
import forcefield;
import vdwparameters;
import interactions_phast;
import double3;
import double4;
import units;
import sample_movies;
import threadpool;
import mc_moves_probabilities;
import mc_moves_move_types;
import reaction;
import reactions;
import cross_links;
import polymer_links;
import polymer_reactions;
import polymerization_settings;
import bond_potential;
import bend_potential;
import partition_function;
import property_lambda_probability_histogram;
import transition_matrix;
import isotherm_bet;
import transition_matrix_nd;
import simulation_schedule;
import property_conventional_rdf;
import property_rdf;
import property_density_grid;
import property_energy_histogram;
import property_number_of_molecules_histogram;
import molecule_property_settings;
import property_volume_evolution;
import property_number_of_molecules_evolution;
import property_msd;
import property_radical_waiting_times;
import property_polymer_chains;
import property_vacf;
import property_elastic_constants_fluctuation;
import write_lammps_data;
import thermostat;
import thermobarostat;
import cif_reader;
import running_energy;
import minimization_cell_layout;
import phonon_kpath;
import spatial_decomposition_settings;
import dctst_moves;
import spatial_decomposition_device_step;

bool resolveHybridTM(bool automaticWindows, bool automaticEquilibration,
                     std::optional<bool> sharedBias, std::optional<bool> hybridTM)
{
  if (hybridTM.value_or(false) && !sharedBias.value_or(true))
    throw std::runtime_error("[ParallelTMMC]: HybridTM requires TMMCSharedBias\n");
  return hybridTM.value_or(automaticWindows && automaticEquilibration && sharedBias.value_or(true));
}

void TMMCRefinementTolerances::validate() const
{
  for (const auto& [key, value] : {std::pair{"TMMCEquilibrationWindowDrift", windowDrift},
                                   std::pair{"TMMCEquilibrationLinkDrift", linkDrift},
                                   std::pair{"TMMCEquilibrationBiasChange", biasChange}})
    if (!isFiniteValue(value) || !(value > 0.0))
      throw std::runtime_error(std::format("ParallelTMMC: '{}' must be a positive finite number", key));
}

int3 parseInt3(const std::string& item, auto json)
{
  if (json.is_array())
  {
    if (json.size() != 3)
    {
      throw std::runtime_error(
          std::format("[Input reader]: key '{}', value {} should be array of 3 integer numbers\n", item, json.dump()));
    }
    int3 value{};
    try
    {
      value.x = json[0].template get<std::int32_t>();
      value.y = json[1].template get<std::int32_t>();
      value.z = json[2].template get<std::int32_t>();
      return value;
    }
    catch (nlohmann::json::exception& ex)
    {
      throw std::runtime_error(
          std::format("[Input reader]: key '{}', value {} should be array of 3 integer numbers\n", item, json.dump()));
    }
  }
  throw std::runtime_error(
      std::format("[Input reader]: key '{}', value {} should be array of 3 integer  numbers\n", item, json.dump()));
}

double3 parseDouble3(const std::string& item, auto json)
{
  if (json.is_array())
  {
    if (json.size() != 3)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: key '{}', value {} should be array of 3 floatng point numbers\n", item, json.dump()));
    }
    double3 value{};
    try
    {
      value.x = json[0].template get<double>();
      value.y = json[1].template get<double>();
      value.z = json[2].template get<double>();
      return value;
    }
    catch (nlohmann::json::exception& ex)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: key '{}', value {} should be array of 3 floating point numbers\n", item, json.dump()));
    }
  }
  throw std::runtime_error(std::format(
      "[Input reader]: key '{}', value {} should be array of 3 floating point numbers\n", item, json.dump()));
}

bool jsonIsAuto(const auto& json)
{
  return json.is_string() && caseInSensStringCompare(json.template get<std::string>(), "auto");
}

template <typename T>
std::vector<T> parseList(std::size_t size, const std::string& item, auto json)
{
  if (json.is_array())
  {
    std::vector<T> values{};
    try
    {
      values = json.template get<std::vector<T>>();
    }
    catch (nlohmann::json::exception& ex)
    {
      throw std::runtime_error(std::format(
          "[Input reader (parseList)]: key '{}', value {} should be array of numbers\n", item, json.dump()));
    }

    if (values.empty())
    {
      throw std::runtime_error(std::format(
          "[Input reader (parseList)]: key '{}' needs at least one value, an empty list was given\n", item));
    }
    // resize to 'size' using the last value to fill the new ones
    values.resize(size, values.back());

    return values;
  }
  throw std::runtime_error(
      std::format("[Input reader (parseList)]: key '{}', value {} should be array of numbers\n", item, json.dump()));
}

// A list of counts (numbers of molecules, stoichiometric coefficients). The conversion of the JSON library to an
// unsigned integer takes every number: -1 wrapped around to 18446744073709551615 molecules to create (or reactants
// of a reaction), and 1.5 was cut down to 1. Every element has to be a non-negative integer, also when written as
// a floating-point number (2.0, 1e2).
std::vector<std::size_t> parseCountList(const std::string& key, const auto& json)
{
  if (!json.is_array())
  {
    throw std::runtime_error(
        std::format("[Input reader]: '{}' must be a list of non-negative integers, not {}\n", key, json.dump()));
  }
  std::vector<std::size_t> values{};
  values.reserve(json.size());
  for (const auto& element : json)
  {
    if (element.is_number_unsigned())
    {
      values.push_back(element.template get<std::size_t>());
      continue;
    }
    const double number = element.is_number_float() ? element.template get<double>() : -1.0;
    if (!(number >= 0.0) || !(number <= 9007199254740992.0) || std::floor(number) != number)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: '{}' must be a list of non-negative integers, {} is not one (in {})\n", key,
          element.dump(), json.dump()));
    }
    values.push_back(static_cast<std::size_t>(number));
  }
  return values;
}

// 'Name' is an identity that ends up in output filenames (bias factors, density grids, ...), so it
// may not be a path; 'FileName' is the keyword for loading a definition from a path.
void checkNameIsNotAPath(const std::string& owner, const std::string& name)
{
  if (name.find('/') != std::string::npos || name.find('\\') != std::string::npos)
  {
    throw std::runtime_error(std::format(
        "[Input reader]: {} 'Name' '{}' contains a directory separator; 'Name' is an identity used in output "
        "filenames. Use 'FileName' to load the definition from a path (the name is then derived from the file "
        "stem, or set 'Name' explicitly to override it).\n",
        owner, name));
  }
}

std::string deriveNameFromFileName(const std::string& owner, const std::string& fileName)
{
  std::string stem = std::filesystem::path(fileName).stem().string();
  if (stem.empty() || stem == "." || stem == "..")
  {
    throw std::runtime_error(std::format(
        "[Input reader]: {} 'FileName' '{}' has no usable file stem to derive a name from; set 'Name' explicitly\n",
        owner, fileName));
  }
  return stem;
}

// The molecule file of a component with a 'MoleculeDefinition': '<fileName>.json' in the working directory first,
// then '<definition>/<fileName>.json' in the working directory and in the installed
// 'share/raspa3/molecules' of RASPA_DIR (the key was read and ignored, so the installed definitions were never found).
// Without a definition the component reader looks in the working directory and directly in RASPA_DIR.
std::string resolveMoleculeFileName(const std::string& fileName, const std::string& definition)
{
  const std::string file = addExtension(fileName, ".json");
  if (std::filesystem::exists(file)) return fileName;

  std::vector<std::filesystem::path> candidates{std::filesystem::path(definition) / file};
  const char* raspaDirectory = std::getenv("RASPA_DIR");
  if (raspaDirectory)
  {
    candidates.push_back(std::filesystem::path(raspaDirectory) / "share" / "raspa3" / "molecules" /
                         definition / file);
  }
  std::string tried = std::format("'{}'", file);
  for (const std::filesystem::path& candidate : candidates)
  {
    if (std::filesystem::exists(candidate)) return candidate.string();
    tried += std::format(", '{}'", candidate.string());
  }
  throw std::runtime_error(std::format("[Input reader]: molecule '{}' of 'MoleculeDefinition' '{}' not found, tried {}{}\n",
                                       fileName, definition, tried,
                                       raspaDirectory ? "" : " (RASPA_DIR is not set)"));
}

namespace
{
// The 'Polymerization' block of the system (see PolymerizationSettings and PolymerLinkTable): the reaction
// parameters of the driver and the type-based bonded tables of the product.
void readPolymerization(const nlohmann::basic_json<nlohmann::raspa_map>& value, System& system,
                        PolymerizationSettings& settings)
{
  if (!value.contains("Polymerization")) return;
  const auto& block = value["Polymerization"];
  if (!block.is_object())
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' must be an object\n");
  }

  auto readUnsigned = [&](const nlohmann::basic_json<nlohmann::raspa_map>& object, const char* key, std::size_t& target)
  {
    if (!object.contains(key)) return;
    if (!object[key].is_number_unsigned())
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'Polymerization' '{}' must be an unsigned integer\n", key));
    }
    target = object[key].get<std::size_t>();
  };
  auto readNumber = [&](const nlohmann::basic_json<nlohmann::raspa_map>& object, const char* key, double& target)
  {
    if (!object.contains(key)) return;
    if (!object[key].is_number())
    {
      throw std::runtime_error(std::format("[Input reader]: 'Polymerization' '{}' must be a number\n", key));
    }
    target = object[key].get<double>();
  };
  auto readBoolean = [&](const nlohmann::basic_json<nlohmann::raspa_map>& object, const char* key, bool& target)
  {
    if (!object.contains(key)) return;
    if (!object[key].is_boolean())
    {
      throw std::runtime_error(std::format("[Input reader]: 'Polymerization' '{}' must be a boolean\n", key));
    }
    target = object[key].get<bool>();
  };

  readUnsigned(block, "ScanEvery", settings.scanEvery);
  readUnsigned(block, "StartCycle", settings.startCycle);
  readNumber(block, "TargetConversion", settings.targetConversion);
  readUnsigned(block, "RelaxationSteps", settings.relaxationSteps);
  readUnsigned(block, "MaximumReactionsPerScan", settings.maximumReactionsPerScan);
  readBoolean(block, "WriteBondLog", settings.writeBondLog);
  readBoolean(block, "WriteTopology", settings.writeTopology);
  readBoolean(block, "WriteEventFrames", settings.writeEventFrames);
  readUnsigned(block, "EventFrameEvery", settings.eventFrameEvery);
  if (block.contains("TemplateFile"))
  {
    if (!block["TemplateFile"].is_string())
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'TemplateFile' must be a string\n");
    }
    settings.templateFile = block["TemplateFile"].get<std::string>();
  }
  if (settings.eventFrameEvery == 0)
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' 'EventFrameEvery' must be positive\n");
  }
  if (settings.scanEvery == 0)
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' 'ScanEvery' must be positive\n");
  }
  if (settings.targetConversion < 0.0 || settings.targetConversion > 1.0)
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' 'TargetConversion' must lie in [0, 1]\n");
  }

  for (const char* key : {"Initiation", "Propagation", "Termination"})
  {
    if (block.contains(key))
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'Polymerization' '{}' is no longer supported; the reactions are given as rules in the "
          "'Reactions' list (see the manual, 'Polymerization')\n",
          key));
    }
  }

  // ---- the reaction rules -----------------------------------------------------------------------------------------
  PolymerLinkTable& table = system.polymerLinks;
  ReactionScheme& scheme = table.scheme;
  scheme = ReactionScheme{};
  // "A.role" -> RoleRef
  auto parseRoleRef = [&](const nlohmann::basic_json<nlohmann::raspa_map>& item, const std::string& rule,
                          const char* where) -> RoleRef
  {
    if (!item.is_string())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'Polymerization' reaction '{}': '{}' must name atoms as strings 'Label.role'\n", rule, where));
    }
    const std::string text = item.get<std::string>();
    const std::size_t dot = text.find('.');
    if (dot == std::string::npos || dot == 0 || dot + 1 >= text.size())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'Polymerization' reaction '{}': '{}' entry '{}' must have the form 'Label.role'\n", rule,
          where, text));
    }
    return RoleRef{text.substr(0, dot), text.substr(dot + 1)};
  };
  if (!block.contains("Reactions"))
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' needs a 'Reactions' list\n");
  }
  if (!block["Reactions"].is_array())
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' 'Reactions' must be an array of objects\n");
  }
  for (const auto& item : block["Reactions"])
  {
    if (!item.is_object())
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'Reactions' must be an array of objects\n");
    }
    ReactionRule rule{};
    rule.name = item.contains("Name") && item["Name"].is_string()
                    ? item["Name"].get<std::string>()
                    : std::format("reaction {}", scheme.rules.size() + 1);
    const std::string& name = rule.name;
    for (const ReactionRule& other : scheme.rules)
    {
      if (other.name == name)
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'Polymerization' reaction name '{}' is used twice\n", name));
      }
    }

    // the reactants: [{"Label": "R", "Type": "acrylate", "State": "radical"}, ...] (labels default to "A", "B")
    if (!item.contains("Reactants") || !item["Reactants"].is_array() || item["Reactants"].empty() ||
        item["Reactants"].size() > 2)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'Polymerization' reaction '{}': 'Reactants' must be an array of one or two objects\n", name));
    }
    for (std::size_t i = 0; const auto& reactantJson : item["Reactants"])
    {
      if (!reactantJson.is_object() || !reactantJson.contains("Type") || !reactantJson["Type"].is_string() ||
          !reactantJson.contains("State") || !reactantJson["State"].is_string())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': every reactant needs a 'Type' and a 'State' (strings)\n",
            name));
      }
      ReactionRule::Reactant reactant{};
      reactant.label = reactantJson.contains("Label") && reactantJson["Label"].is_string()
                           ? reactantJson["Label"].get<std::string>()
                           : std::string(i == 0 ? "A" : "B");
      reactant.type = reactantJson["Type"].get<std::string>();
      reactant.state = reactantJson["State"].get<std::string>();
      for (const ReactionRule::Reactant& other : rule.reactants)
      {
        if (other.label == reactant.label)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': the reactant label '{}' is used twice\n", name,
              reactant.label));
        }
      }
      rule.reactants.push_back(reactant);
      ++i;
    }
    rule.products.resize(rule.reactants.size());

    // the products: [{"Label": "R", "State": "dead", "Retype": {"head": "CH2_bb"}}, ...]; a reactant without a
    // product entry is unchanged
    if (item.contains("Products"))
    {
      if (!item["Products"].is_array())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'Products' must be an array of objects\n", name));
      }
      for (const auto& productJson : item["Products"])
      {
        if (!productJson.is_object())
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': 'Products' must be an array of objects\n", name));
        }
        const std::string label = productJson.contains("Label") && productJson["Label"].is_string()
                                      ? productJson["Label"].get<std::string>()
                                      : rule.reactants[0].label;
        const std::optional<std::uint8_t> index = rule.reactantOf(label);
        if (!index.has_value())
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': product label '{}' matches no reactant\n", name, label));
        }
        ReactionRule::Product& product = rule.products[index.value()];
        if (productJson.contains("State"))
        {
          if (!productJson["State"].is_string())
          {
            throw std::runtime_error(std::format(
                "[Input reader]: 'Polymerization' reaction '{}': product 'State' must be a string\n", name));
          }
          product.state = productJson["State"].get<std::string>();
        }
        if (productJson.contains("Retype"))
        {
          if (!productJson["Retype"].is_object())
          {
            throw std::runtime_error(std::format(
                "[Input reader]: 'Polymerization' reaction '{}': 'Retype' must be an object role -> pseudo-atom\n",
                name));
          }
          for (const auto& [role, typeName] : productJson["Retype"].items())
          {
            if (!typeName.is_string())
            {
              throw std::runtime_error(std::format(
                  "[Input reader]: 'Polymerization' reaction '{}': 'Retype' '{}' must name a pseudo-atom\n", name,
                  role));
            }
            product.retype.emplace_back(role, typeName.get<std::string>());
          }
        }
      }
    }

    // "Capture": {"Atoms": ["R.tail", "M.head"], "Radius": 4.0}
    if (item.contains("Capture"))
    {
      const auto& capture = item["Capture"];
      if (!capture.is_object() || !capture.contains("Atoms") || !capture["Atoms"].is_array() ||
          capture["Atoms"].size() != 2)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'Capture' must be an object with 'Atoms' (two "
            "'Label.role' strings) and 'Radius'\n",
            name));
      }
      rule.capture = std::array<RoleRef, 2>{parseRoleRef(capture["Atoms"][0], name, "Capture"),
                                            parseRoleRef(capture["Atoms"][1], name, "Capture")};
      if (capture.contains("Radius"))
      {
        if (!capture["Radius"].is_number() || capture["Radius"].get<double>() <= 0.0)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': 'Capture' 'Radius' must be a positive number\n", name));
        }
        rule.captureRadius = capture["Radius"].get<double>();
      }
    }

    // "FormBonds": [["R.tail", "M.head"], ...]
    if (item.contains("FormBonds"))
    {
      if (!item["FormBonds"].is_array())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'FormBonds' must be an array of pairs\n", name));
      }
      for (const auto& pair : item["FormBonds"])
      {
        if (!pair.is_array() || pair.size() != 2)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': every entry of 'FormBonds' must be a pair of "
              "'Label.role' strings\n",
              name));
        }
        rule.formBonds.push_back({parseRoleRef(pair[0], name, "FormBonds"), parseRoleRef(pair[1], name, "FormBonds")});
      }
    }

    // "BreakBonds": [["E.carbon", "E.oxygen"], ...] (bonds of the molecule topology within one group)
    if (item.contains("BreakBonds"))
    {
      if (!item["BreakBonds"].is_array())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'BreakBonds' must be an array of pairs\n", name));
      }
      for (const auto& pair : item["BreakBonds"])
      {
        if (!pair.is_array() || pair.size() != 2)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': every entry of 'BreakBonds' must be a pair of "
              "'Label.role' strings\n",
              name));
        }
        rule.breakBonds.push_back(
            {parseRoleRef(pair[0], name, "BreakBonds"), parseRoleRef(pair[1], name, "BreakBonds")});
      }
    }

    // "Stereo": {"Centre": "R.tail", "Substituents": ["R.head", "M.head", "R.side"], "Next": "M"} or a list of them
    if (item.contains("Stereo"))
    {
      auto readStereo = [&](const nlohmann::basic_json<nlohmann::raspa_map>& stereoJson)
      {
        if (!stereoJson.is_object() || !stereoJson.contains("Centre") || !stereoJson.contains("Substituents") ||
            !stereoJson["Substituents"].is_array() || stereoJson["Substituents"].size() != 3)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'Polymerization' reaction '{}': every 'Stereo' entry needs a 'Centre' and three "
              "'Substituents' ('Label.role' strings)\n",
              name));
        }
        ReactionRule::Stereo stereo{};
        stereo.centre = parseRoleRef(stereoJson["Centre"], name, "Stereo");
        for (std::size_t k = 0; k < 3; ++k)
        {
          stereo.substituents[k] = parseRoleRef(stereoJson["Substituents"][k], name, "Stereo");
        }
        if (stereoJson.contains("Next"))
        {
          if (!stereoJson["Next"].is_string())
          {
            throw std::runtime_error(std::format(
                "[Input reader]: 'Polymerization' reaction '{}': 'Stereo' 'Next' must be a reactant label\n", name));
          }
          stereo.next = stereoJson["Next"].get<std::string>();
        }
        rule.stereo.push_back(stereo);
      };
      if (item["Stereo"].is_array())
      {
        for (const auto& stereoJson : item["Stereo"]) readStereo(stereoJson);
      }
      else
      {
        readStereo(item["Stereo"]);
      }
    }

    if (item.contains("Probability"))
    {
      if (!item["Probability"].is_number())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'Probability' must be a number\n", name));
      }
      rule.probability = item["Probability"].get<double>();
    }
    if (item.contains("RateConstant"))
    {
      if (!item["RateConstant"].is_number())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'RateConstant' must be a number [1/ps]\n", name));
      }
      rule.rateConstant = item["RateConstant"].get<double>();
    }
    if (item.contains("OrientationTemperature"))
    {
      if (!item["OrientationTemperature"].is_number())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'OrientationTemperature' must be a number [K]\n", name));
      }
      rule.orientationTemperature = item["OrientationTemperature"].get<double>();
    }
    if (item.contains("AllowIntramolecular"))
    {
      if (!item["AllowIntramolecular"].is_boolean())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'AllowIntramolecular' must be a boolean\n", name));
      }
      rule.allowIntramolecular = item["AllowIntramolecular"].get<bool>();
    }
    if (item.contains("InitialEvents"))
    {
      if (!item["InitialEvents"].is_number_unsigned())
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' reaction '{}': 'InitialEvents' must be an unsigned integer\n", name));
      }
      rule.initialEvents = item["InitialEvents"].get<std::size_t>();
    }
    scheme.rules.push_back(std::move(rule));
  }
  if (scheme.rules.empty())
  {
    throw std::runtime_error("[Input reader]: 'Polymerization' 'Reactions' must contain at least one reaction\n");
  }

  // "Conversion": {"Type": "acrylate", "States": ["radical", "dead"]} or a list of them
  if (block.contains("Conversion"))
  {
    auto readConversion = [&](const nlohmann::basic_json<nlohmann::raspa_map>& conversionJson)
    {
      if (!conversionJson.is_object() || !conversionJson.contains("Type") || !conversionJson["Type"].is_string() ||
          !conversionJson.contains("States") || !conversionJson["States"].is_array())
      {
        throw std::runtime_error(
            "[Input reader]: 'Polymerization' 'Conversion' entries need a 'Type' (string) and 'States' (array of "
            "strings)\n");
      }
      ReactionScheme::Conversion conversion{};
      conversion.type = conversionJson["Type"].get<std::string>();
      for (const auto& state : conversionJson["States"])
      {
        if (!state.is_string())
        {
          throw std::runtime_error("[Input reader]: 'Polymerization' 'Conversion' 'States' must be strings\n");
        }
        conversion.states.push_back(state.get<std::string>());
      }
      scheme.conversion.push_back(conversion);
    };
    if (block["Conversion"].is_array())
    {
      for (const auto& conversionJson : block["Conversion"]) readConversion(conversionJson);
    }
    else
    {
      readConversion(block["Conversion"]);
    }
  }

  // the tacticity: "Tacticity" : "Isotactic" or "Tacticity" : {"Type" : "Atactic", "MesoProbability" : 0.5, ...}
  if (block.contains("Tacticity"))
  {
    const auto& tacticity = block["Tacticity"];
    auto readType = [&](const nlohmann::basic_json<nlohmann::raspa_map>& typeValue)
    {
      if (!typeValue.is_string())
      {
        throw std::runtime_error("[Input reader]: 'Polymerization' 'Tacticity' 'Type' must be a string\n");
      }
      const std::string name = typeValue.get<std::string>();
      if (caseInSensStringCompare(name, "None"))
        settings.tacticity = Tacticity::None;
      else if (caseInSensStringCompare(name, "Isotactic"))
        settings.tacticity = Tacticity::Isotactic;
      else if (caseInSensStringCompare(name, "Syndiotactic"))
        settings.tacticity = Tacticity::Syndiotactic;
      else if (caseInSensStringCompare(name, "Atactic"))
        settings.tacticity = Tacticity::Atactic;
      else
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'Polymerization' 'Tacticity' '{}' unknown (use 'None', 'Isotactic', 'Syndiotactic' or "
            "'Atactic')\n",
            name));
      }
    };
    if (tacticity.is_string())
    {
      readType(tacticity);
    }
    else if (tacticity.is_object())
    {
      if (tacticity.contains("Type")) readType(tacticity["Type"]);
      readNumber(tacticity, "MesoProbability", settings.mesoProbability);
      readBoolean(tacticity, "StereoSelective", settings.stereoSelective);
      readNumber(tacticity, "ForceConstant", settings.chiralForceConstant);
      readNumber(tacticity, "ReferenceVolume", settings.chiralReferenceVolume);
    }
    else
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'Tacticity' must be a string or an object\n");
    }
    if (settings.mesoProbability < 0.0 || settings.mesoProbability > 1.0)
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'Tacticity' 'MesoProbability' must lie in [0, 1]\n");
    }
    if (settings.chiralForceConstant < 0.0)
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'Tacticity' 'ForceConstant' must be non-negative\n");
    }
    if (settings.chiralReferenceVolume <= 0.0 || settings.chiralReferenceVolume > 1.0)
    {
      throw std::runtime_error("[Input reader]: 'Polymerization' 'Tacticity' 'ReferenceVolume' must lie in (0, 1]\n");
    }
  }

  // the type-based bonded tables of the product: from the template file first, then the inline tables
  if (!settings.templateFile.empty())
  {
    std::string fileName = settings.templateFile;
    if (!fileName.ends_with(".json")) fileName += ".json";
    if (!std::filesystem::exists(fileName))
    {
      const char* env_p = std::getenv("RASPA_DIR");
      if (env_p) fileName = env_p + std::string("/") + fileName;
    }
    if (!std::filesystem::exists(fileName))
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'Polymerization' 'TemplateFile' '{}' not found\n", settings.templateFile));
    }
    std::ifstream stream{fileName};
    nlohmann::basic_json<nlohmann::raspa_map> templateData{};
    try
    {
      templateData = nlohmann::json::parse(stream);
    }
    catch (nlohmann::json::parse_error& ex)
    {
      throw std::runtime_error(std::format("[Input reader]: parse error in 'TemplateFile' '{}' at byte {}\n{}\n",
                                           fileName, ex.byte, ex.what()));
    }
    table.templates.read(templateData, system.forceField);
  }
  table.templates.read(block, system.forceField);
  table.templates.resolve(system.forceField);
  table.relaxationSteps = settings.relaxationSteps;

  bool anyGroup = false;
  for (const Component& component : system.components)
  {
    if (!component.reactiveGroups.empty()) anyGroup = true;
  }
  if (!anyGroup)
  {
    throw std::runtime_error(
        "[Input reader]: 'Polymerization' is defined but no component declares 'ReactiveGroups'\n");
  }
  if (table.templates.empty())
  {
    throw std::runtime_error(
        "[Input reader]: 'Polymerization' needs the bonded tables of the product ('Bonds', 'Bends', 'Torsions' or a "
        "'TemplateFile')\n");
  }

  // the rules against the groups of the components and the force field
  scheme.resolve(system.components, system.forceField);
}

// Cross-links (see CrossLinkTable): the bond types of the system ('CrossLinkBonds'), the links present
// at the start ('InitialCrossLinks'), and the restrictions on the moves of the reactive components.
void readCrossLinks(const nlohmann::basic_json<nlohmann::raspa_map>& value, System& system)
{
  CrossLinkTable& table = system.crossLinks;

  if (value.contains("CrossLinkBonds"))
  {
    const auto& list = value["CrossLinkBonds"];
    if (!list.is_array())
    {
      throw std::runtime_error("[Input reader]: 'CrossLinkBonds' must be an array of objects\n");
    }
    for (const auto& item : list)
    {
      if (!item.is_object())
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'CrossLinkBonds' entry {} must be an object\n", item.dump()));
      }
      try
      {
        CrossLinkBondType bondType{};
        const auto sites = item.at("Sites").get<std::vector<std::string>>();
        if (sites.size() != 2)
        {
          throw std::runtime_error("'Sites' must list exactly two reactive-site type names");
        }
        bondType.siteTypeA = sites[0];
        bondType.siteTypeB = sites[1];

        const auto& bond = item.at("Bond");
        if (!bond.is_array() || bond.size() != 2)
        {
          throw std::runtime_error("'Bond' must be [\"POTENTIAL\", [parameters...]]");
        }
        std::string bondName = bond[0].get<std::string>();
        std::ranges::transform(bondName, bondName.begin(), [](unsigned char c) { return std::toupper(c); });
        if (!BondPotential::definitionForString.contains(bondName))
        {
          throw std::runtime_error(std::format("unknown bond potential '{}'", bond[0].get<std::string>()));
        }
        bondType.bond = BondPotential({0, 1}, BondPotential::definitionForString.at(bondName),
                                      bond[1].get<std::vector<double>>());
        if (bondType.bond.type == BondType::Fixed || bondType.bond.type == BondType::None)
        {
          throw std::runtime_error("a cross-link bond needs a proper (non-fixed) bond potential");
        }

        if (item.contains("JunctionBend"))
        {
          const auto& bend = item["JunctionBend"];
          if (!bend.is_array() || bend.size() != 2)
          {
            throw std::runtime_error("'JunctionBend' must be [\"POTENTIAL\", [parameters...]]");
          }
          std::string bendName = bend[0].get<std::string>();
          std::ranges::transform(bendName, bendName.begin(), [](unsigned char c) { return std::toupper(c); });
          if (!BendPotential::definitionForString.contains(bendName))
          {
            throw std::runtime_error(std::format("unknown bend potential '{}'", bend[0].get<std::string>()));
          }
          // a FIXED or RIGID bend is a constraint without energy, which nothing holds across a link: it had no force
          // at all (as the polymer bends, which refuse it)
          const BendType junctionType = BendPotential::definitionForString.at(bendName);
          if (junctionType == BendType::Fixed || junctionType == BendType::Rigid)
          {
            throw std::runtime_error(
                "'JunctionBend' cannot be FIXED or RIGID (it would have no force); use a stiff "
                "HARMONIC bend");
          }
          bondType.junctionBend = BendPotential({0, 1, 2}, junctionType, bend[1].get<std::vector<double>>());
        }

        if (item.contains("CaptureRadius")) bondType.captureRadius = item["CaptureRadius"].get<double>();
        if (bondType.captureRadius <= 0.0) throw std::runtime_error("'CaptureRadius' must be positive");
        if (item.contains("FormationEnergy"))
        {
          bondType.formationEnergy = item["FormationEnergy"].get<double>() * Units::KelvinToEnergy;
        }

        table.bondTypes.push_back(bondType);
      }
      catch (std::exception const& e)
      {
        throw std::runtime_error(
            std::format("[Input reader]: error in 'CrossLinkBonds' entry {}: {}\n", item.dump(), e.what()));
      }
    }
  }

  const bool usesCrossLinkMoves =
      system.mc_moves_probabilities.getProbability(Move::Types::CrossLinkSwap) > 0.0 ||
      system.mc_moves_probabilities.getProbability(Move::Types::CrossLinkFormationScission) > 0.0 ||
      system.mc_moves_probabilities.getProbability(Move::Types::CrossLinkExchange) > 0.0;
  if (usesCrossLinkMoves && table.bondTypes.empty())
  {
    throw std::runtime_error(
        "[Input reader]: the cross-link moves need at least one bond type in 'CrossLinkBonds'\n");
  }

  // Every site type of the bond types must exist on some component, and reactive components must
  // not use moves that move, regrow, replace or remove molecules as a whole in ways the cross-link
  // bookkeeping does not follow.
  bool anyReactiveComponent = false;
  for (const Component& component : system.components)
  {
    if (component.reactiveSites.empty()) continue;
    anyReactiveComponent = true;

    if (component.hasFractionalMolecule)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: component '{}' has reactive sites and a fractional molecule; the cross-link moves "
          "do not support CFCMC-type moves for reactive components\n",
          component.name));
    }
    const std::array prohibited{Move::Types::IdentityChangeCBMC, Move::Types::IdentitySwitchCBMC,
                                Move::Types::PairSwapCBMC,       Move::Types::PairSwap,
                                Move::Types::GroupSwap,          Move::Types::GroupSwapCBMC,
                                Move::Types::GroupSwapCFCMC,     Move::Types::GroupSwapCBCFCMC,
                                Move::Types::PairSwapCFCMC,      Move::Types::PairSwapCBCFCMC,
                                Move::Types::SwapCFCMC,          Move::Types::SwapCBCFCMC,
                                Move::Types::Reptation,          Move::Types::DoubleBridging,
                                Move::Types::IntramolecularDoubleRebridging};
    for (const Move::Types moveType : prohibited)
    {
      if (component.mc_moves_probabilities.getProbability(moveType) > 0.0)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: component '{}' has reactive sites (cross-links) and enables the '{}' move, which "
            "is not supported for reactive components\n",
            component.name, Move::moveNames[std::to_underlying(moveType)]));
      }
    }
  }
  if (!table.bondTypes.empty() && !anyReactiveComponent)
  {
    throw std::runtime_error(
        "[Input reader]: 'CrossLinkBonds' are defined but no component declares 'ReactiveSites'\n");
  }
  // A site that can carry two links forms a bend between its partners (as a bonded atom with two bonds does);
  // the bend has to be stated, a bend with a zero force constant when no bend is wanted.
  if (!table.bondTypes.empty())
  {
    for (const Component& component : system.components)
    {
      for (const ReactiveSite& site : component.reactiveSites)
      {
        if (site.valence > 1 && !site.linkBend.has_value())
        {
          throw std::runtime_error(std::format(
              "[Input reader]: reactive site (atom {}, type '{}') of component '{}' has valence {} but no 'LinkBend'; "
              "two links of one site form the bend partner-site-partner, give it as \"LinkBend\" : [\"POTENTIAL\", "
              "[parameters...]] in the 'ReactiveSites' entry (for example [\"HARMONIC\", [0.0, 120.0]] for no bend)\n",
              site.atom, site.siteType, component.name, site.valence));
        }
      }
    }
  }
  for (const CrossLinkBondType& bondType : table.bondTypes)
  {
    for (const std::string& siteType : {bondType.siteTypeA, bondType.siteTypeB})
    {
      const bool found = std::ranges::any_of(system.components,
                                             [&](const Component& component)
                                             {
                                               return std::ranges::any_of(component.reactiveSites,
                                                                          [&](const ReactiveSite& site)
                                                                          { return site.siteType == siteType; });
                                             });
      if (!found)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: 'CrossLinkBonds' refers to reactive-site type '{}' that no component declares\n",
            siteType));
      }
    }
  }
  const std::array crossSystemProhibited{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC,
                                         Move::Types::GibbsSwapCFCMC,
                                         Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
                                         Move::Types::GibbsConventionalCBCFCMC,
                                         Move::Types::GibbsIdentityChangeCBMC};
  if (anyReactiveComponent)
  {
    for (const Component& component : system.components)
    {
      for (const Move::Types moveType : crossSystemProhibited)
      {
        if (component.mc_moves_probabilities.getProbability(moveType) > 0.0)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: cross-links (reactive sites) can not be combined with the '{}' move\n",
              Move::moveNames[std::to_underlying(moveType)]));
        }
      }
    }
    if (!system.reactions.list.empty())
    {
      throw std::runtime_error("[Input reader]: cross-links (reactive sites) can not be combined with reactions\n");
    }
  }

  if (value.contains("InitialCrossLinks"))
  {
    const auto& list = value["InitialCrossLinks"];
    if (!list.is_array())
    {
      throw std::runtime_error("[Input reader]: 'InitialCrossLinks' must be an array of [[c, m, a], [c, m, a]]\n");
    }
    for (const auto& item : list)
    {
      try
      {
        const auto pair = item.get<std::vector<std::vector<std::size_t>>>();
        if (pair.size() != 2 || pair[0].size() != 3 || pair[1].size() != 3)
        {
          throw std::runtime_error("expected two [component, molecule, atom] triples");
        }
        auto makeSite = [&](const std::vector<std::size_t>& t)
        {
          if (t[0] >= system.components.size())
          {
            throw std::runtime_error(std::format("component index {} out of range", t[0]));
          }
          const Component& component = system.components[t[0]];
          if (t[1] >= system.numberOfIntegerMoleculesPerComponent[t[0]])
          {
            throw std::runtime_error(
                std::format("molecule index {} of component '{}' exceeds the {} initial molecules", t[1],
                            component.name, system.numberOfIntegerMoleculesPerComponent[t[0]]));
          }
          if (!std::ranges::any_of(component.reactiveSites, [&](const ReactiveSite& s) { return s.atom == t[2]; }))
          {
            throw std::runtime_error(
                std::format("atom {} of component '{}' is not a reactive site", t[2], component.name));
          }
          return CrossLinkSite{static_cast<std::uint32_t>(t[0]), static_cast<std::uint32_t>(t[1]),
                               static_cast<std::uint32_t>(t[2])};
        };
        const CrossLinkSite a = makeSite(pair[0]);
        const CrossLinkSite b = makeSite(pair[1]);
        if (a.sameMolecule(b)) throw std::runtime_error("a cross-link must connect two different molecules");
        if (table.isLinked(a, b)) throw std::runtime_error("the same pair of sites is linked twice");

        auto siteTypeOf = [&](const CrossLinkSite& site) -> const std::string&
        {
          const Component& component = system.components[site.componentId];
          return std::ranges::find_if(component.reactiveSites,
                                      [&](const ReactiveSite& s) { return s.atom == site.atomIndex; })
              ->siteType;
        };
        const std::optional<std::size_t> bondTypeId = table.findBondType(siteTypeOf(a), siteTypeOf(b));
        if (!bondTypeId.has_value())
        {
          throw std::runtime_error(
              std::format("no bond type in 'CrossLinkBonds' for site types '{}' and '{}'", siteTypeOf(a), siteTypeOf(b)));
        }
        table.addLink(CrossLink{a, b, bondTypeId.value()});
      }
      catch (std::exception const& e)
      {
        throw std::runtime_error(
            std::format("[Input reader]: error in 'InitialCrossLinks' entry {}: {}\n", item.dump(), e.what()));
      }
    }

    // The valences must hold for the initial topology as well.
    for (const CrossLink& link : table.links)
    {
      for (const CrossLinkSite& site : {link.a, link.b})
      {
        const Component& component = system.components[site.componentId];
        const ReactiveSite& reactiveSite = *std::ranges::find_if(
            component.reactiveSites, [&](const ReactiveSite& s) { return s.atom == site.atomIndex; });
        if (table.linkCount(site) > reactiveSite.valence)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'InitialCrossLinks': atom {} of molecule {} of component '{}' carries {} links, "
              "more than its valence {}\n",
              site.atomIndex, site.moleculeIndex, component.name, table.linkCount(site), reactiveSite.valence));
        }
      }
    }
  }

  // The CBMC regrowth of a linked molecule keeps its linked sites in place. The growth plans for every
  // possible set of linked sites (and their unions with the partial-reinsertion fixed sets) are built
  // now, so an unsupported topology is reported at read time rather than in the middle of a run.
  for (const Component& component : system.components)
  {
    if (component.reactiveSites.empty() || component.atoms.size() < 2) continue;
    const bool regrows = component.mc_moves_probabilities.getProbability(Move::Types::ReinsertionCBMC) > 0.0 ||
                         component.mc_moves_probabilities.getProbability(Move::Types::FractionalReinsertionCBMC) > 0.0 ||
                         component.mc_moves_probabilities.getProbability(Move::Types::PartialReinsertionCBMC) > 0.0;
    if (!regrows) continue;

    std::vector<std::size_t> siteAtoms{};
    for (const ReactiveSite& site : component.reactiveSites) siteAtoms.push_back(site.atom);
    std::ranges::sort(siteAtoms);
    if (siteAtoms.size() > 12) continue;  // too many subsets to prepare; the plans are built on first use

    auto checkPlacedSet = [&](std::vector<std::size_t> placed)
    {
      std::ranges::sort(placed);
      placed.erase(std::ranges::unique(placed).begin(), placed.end());
      if (placed.size() >= component.atoms.size()) return;

      // Two fixed atoms inside one rigid body over-determine its placement.
      for (const Fragment& fragment : component.fragmentGraph.fragments)
      {
        if (!fragment.isRigidBody()) continue;
        std::vector<std::size_t> fixedInFragment{};
        for (std::size_t atom : fragment.atoms)
        {
          if (std::ranges::binary_search(placed, atom)) fixedInFragment.push_back(atom);
        }
        if (fixedInFragment.size() >= 2)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': atoms {} and {} are reactive sites (or fixed atoms) inside the same "
              "rigid body; a rigid body held in place by two of its atoms cannot be regrown. Disable the reinsertion "
              "moves for this component, make the body flexible, or use a single reactive site per rigid body\n",
              component.name, fixedInFragment[0], fixedInFragment[1]));
        }
      }

      try
      {
        component.growthPlan(placed);
      }
      catch (std::exception const& e)
      {
        std::string atoms{};
        for (std::size_t atom : placed) atoms += std::format("{} ", atom);
        throw std::runtime_error(
            std::format("[Input reader]: component '{}' cannot be regrown with its cross-linked sites (atoms {}) kept "
                        "in place: {}",
                        component.name, atoms, e.what()));
      }
    };

    for (std::size_t mask = 1; mask < (std::size_t{1} << siteAtoms.size()); ++mask)
    {
      std::vector<std::size_t> linkedSites{};
      for (std::size_t i = 0; i < siteAtoms.size(); ++i)
      {
        if (mask & (std::size_t{1} << i)) linkedSites.push_back(siteAtoms[i]);
      }
      checkPlacedSet(linkedSites);
      for (const std::vector<std::size_t>& fixedAtoms : component.partialReinsertionFixedAtoms)
      {
        std::vector<std::size_t> placed = linkedSites;
        placed.insert(placed.end(), fixedAtoms.begin(), fixedAtoms.end());
        checkPlacedSet(std::move(placed));
      }
    }
  }
}
}  // namespace

// A count or an index given as an integer: a negative one is an error (read as std::size_t it wrapped round to an
// enormous value)
static std::size_t nonNegativeInteger(const nlohmann::basic_json<nlohmann::raspa_map>& item, const std::string& key)
{
  const std::int64_t value = item[key].get<std::int64_t>();
  if (value < 0)
  {
    throw std::runtime_error(std::format("[Input reader]: '{}' must not be negative (got {})\n", key, value));
  }
  return static_cast<std::size_t>(value);
}


// The keys that take a count (a number of cycles, molecules, bins, steps, an index). JSON has one number type, and a
// count written as 1e5 or 100000.0 is parsed as a floating-point number: the tests on an unsigned integer then
// skipped the key without a word, and the run went on with the default (no cycles). Such a value is taken as the
// integer it is; one that is no non-negative integer is refused.
// The keys of the input are matched without regard to case, and so is this list: a key in another case than the one
// listed here kept its floating-point value, and its count was skipped as before.
struct KeyLessWithoutCase
{
  bool operator()(std::string_view a, std::string_view b) const
  {
    return std::ranges::lexicographical_compare(
        a, b, [](unsigned char x, unsigned char y) { return std::tolower(x) < std::tolower(y); });
  }
};
const std::set<std::string_view, KeyLessWithoutCase> integerValuedKeys = {
      "BETScoutMaximumCycles", "BarostatChainLength", "BinsPerDecadeRadicalWaitingTimes", "BufferLengthVACF",
      "ConstraintMaximumIterations", "ConversionBinsPolymerChains", "CrankshaftMaxSegmentSize",
      "CreateNumberOfMolecules", "ElasticConstantsSampleEvery", "HybridMCMoveNumberOfSteps", "InitialEvents",
      "LagStepsPolymerChains", "LambdaBinIndex", "LambdaExchangeEvery", "LaunchTrajectoryEvery",
      "LowerLimitNumberOfMoleculesHistogram", "MacroStateMaximumNumberOfMolecules",
      "MacroStateMinimumNumberOfMolecules", "MaximumCollectiveShell", "MaximumNumberOfMinimizationSteps",
      "MinimumLengthPolymerChains", "NLDFTGridSize", "NormalModeMoviePeriods", "NormalModeMoviePointsPerPeriod",
      "NumberOfBinsConventionalRDF", "NumberOfBinsEnergyHistogram", "NumberOfBinsMoleculeProperties",
      "NumberOfBinsMoleculeShape", "NumberOfBinsRDF", "NumberOfBlockElementsEndToEndACF",
      "NumberOfBlockElementsMSD", "NumberOfBlocks", "NumberOfBuffersVACF", "NumberOfConstrainedEquilibrationCycles",
      "NumberOfEquilibrationCycles", "NumberOfFreeEnergyBins", "NumberOfInitializationCycles", "NumberOfLambdaBins",
      "NumberOfOrientations", "NumberOfPilotCycles", "NumberOfPreInitializationCycles", "NumberOfProductionCycles",
      "NumberOfReplicas", "NumberOfRespaSteps", "NumberOfThreads", "NumberOfTransmissionCycles",
      "NumberOfTrialMolecules", "NumberOfWaveVectorsMoleculeBackbone", "NumberOfWindowCycles",
      "NumberOfWindowEquilibrationCycles", "NumberOfWindows", "NumberOfYoshidaSuzukiSteps", "OptimizeMCMovesEvery",
      "PPPMInterpolationOrder", "PairComponent", "ParallelTemperingSwapEvery", "PhononDOSNumberOfBins",
      "PhononDispersionPointsPerSegment", "PivotCBMCNumberOfTrialAngles", "PrintEvery", "RandomSeed",
      "RescaleWangLandauEvery", "ReweightingNumberOfPressures", "SampleConventionalRDFEvery",
      "SampleDensityGridEvery", "SampleEndToEndACFEvery", "SampleEnergyHistogramEvery", "SampleEvery",
      "SampleMSDEvery", "SampleMoleculeBackboneEvery", "SampleMoleculePropertiesEvery", "SampleMoleculeShapeEvery",
      "SampleMovieEvery", "SampleNumberOfMoleculesEvolutionEvery", "SampleNumberOfMoleculesHistogramEvery",
      "SamplePolymerChainsEvery", "SampleRDFEvery", "SampleReweightingEvery", "SampleTrajectoryEvery",
      "SampleVACFEvery", "SampleVolumeEvolutionEvery", "StartingBead", "TMMCUpdateEvery", "TMMCMinimumWalkersPerWindow", "TMMCMaximumProductionCycles", "TMMCNumberOfWalkers", "TerminationEvents",
      "TMMCMaximumEquilibrationCycles",
      "ThermostatChainLength", "TrajectoriesPerConfiguration", "UpperLimitNumberOfMoleculesHistogram",
      "WHAMIterations", "WHAMNumberOfPressures", "WhamMaximumIterations", "WriteBinaryRestartEvery",
      "WriteConventionalRDFEvery",
      "WriteDensityGridEvery", "WriteEndToEndACFEvery", "WriteEnergyHistogramEvery", "WriteLammpsDataEvery",
      "WriteMSDEvery", "WriteMoleculeBackboneEvery", "WriteMoleculePropertiesEvery", "WriteMoleculeShapeEvery",
      "WriteNumberOfMoleculesEvolutionEvery", "WriteNumberOfMoleculesHistogramEvery", "WritePolymerChainsEvery",
      "WriteRDFEvery", "WriteRadicalWaitingTimesEvery", "WriteVACFEvery", "WriteVolumeEvolutionEvery",
      // (counts that were read as unsigned integers but were not listed here)
      "EventFrameEvery", "MaxMacrostate", "MaximumReactionsPerScan", "MinMacrostate",
      "PolarizationMaximumIterations", "RelaxationSteps", "SampleTMMCEvery", "ScanEvery", "StartCycle",
      "WHAMMaximumProductionCycles", "WriteRestartEvery", "WriteTMMCEvery",
      // (lists of counts, whose elements are tested as unsigned integers one by one: [2.0, 2.0, 2.0] was refused)
      "CageOccupancies", "CagesPerUnitCell", "DomainGrid", "PhononDOSMesh",
};

static void normalizeIntegerValues(nlohmann::basic_json<nlohmann::raspa_map>& node, bool integerValued, const std::string& key)
{
  if (node.is_object())
  {
    for (auto item = node.begin(); item != node.end(); ++item)
    {
      normalizeIntegerValues(item.value(), integerValuedKeys.contains(item.key()), item.key());
    }
  }
  else if (node.is_array())
  {
    // (the elements of the array of such a key are counts too; other arrays may hold objects)
    for (auto& element : node) normalizeIntegerValues(element, integerValued, key);
  }
  else if (integerValued && node.is_number_float())
  {
    const double number = node.get<double>();
    if (!(number >= 0.0) || !(number <= 9007199254740992.0) || std::floor(number) != number)
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}' should be a non-negative integer, not {}\n", key, node.dump()));
    }
    node = static_cast<std::size_t>(number);
  }
}

#include "joint_tmmc_input.inc"

void InputReader::validateElectrostatics(const System& system, SimulationType driver, bool polymerization)
{
  using enum SimulationType;
  const auto& ff = system.forceField;
  // Validate live data as well as definitions. C++ callers can change the
  // force field, move probabilities or topology after constructing a System.
  system.validateBondDipoles();
  if (ff.mutualPolarization())
  {
    if (driver != MonteCarlo && driver != MolecularDynamics && driver != MolecularDynamicsSpatialDecomposition &&
        driver != EnergyEvaluation)
      throw std::runtime_error("Mutual polarization requires MonteCarlo, EnergyEvaluation, CPU MD or resident GPU MD");
    if (driver == MonteCarlo)
    {
      // The collection matrix needs a physical transition probability even for
      // proposals rejected before the second solve. Do not feed it the screen.
      if (system.tmmc.doTMMC)
        throw std::runtime_error("Mutual polarization does not support transition-matrix sampling");
      const auto validateMoves = [](const MCMoveProbabilities& moves)
      {
        for (std::size_t i = 0; i < moves.probabilities.size(); ++i)
        {
          if (moves.probabilities[i] <= 0.0) continue;
          switch (static_cast<Move::Types>(i))
          {
            case Move::Types::Translation:
            case Move::Types::RandomTranslation:
            case Move::Types::Rotation:
            case Move::Types::RandomRotation:
            case Move::Types::Swap:
            case Move::Types::SwapCBMC:
            case Move::Types::ReinsertionCBMC:
            case Move::Types::PartialReinsertionCBMC:
            case Move::Types::BeadDisplacement:
            case Move::Types::BeadFlip:
            case Move::Types::Pivot:
            case Move::Types::PivotCBMC:
            case Move::Types::Crankshaft:
            case Move::Types::Reptation:
            case Move::Types::ConcertedRotation:
            case Move::Types::DoubleBridging:
            case Move::Types::IntramolecularDoubleRebridging:
            case Move::Types::VolumeChange:
            case Move::Types::AnisotropicVolumeChange:
            case Move::Types::Widom:
              break;
            default:
              throw std::runtime_error(std::format("Mutual polarization does not support the {} move", Move::moveNames[i]));
          }
        }
      };
      validateMoves(system.mc_moves_probabilities);
      for (const auto& component : system.components) validateMoves(component.mc_moves_probabilities);
    }
    if (std::ranges::any_of(system.numberOfFractionalMoleculesPerComponent, [](std::size_t n) { return n != 0; }))
      throw std::runtime_error("Mutual polarization does not support fractional molecules");
  }
  const bool dynamics = driver == MolecularDynamics || driver == MolecularDynamicsSpatialDecomposition;
  const bool mobilePolarization = dynamics || driver == EnergyEvaluation || driver == MonteCarlo ||
      driver == MonteCarloTransitionMatrix || driver == ParallelTMMC || driver == ReweightedHistogram ||
      driver == Minimization;
  if (system.hasBondDipoles() && !mobilePolarization && driver != ParallelTempering &&
      driver != ParallelTemperingMolecularDynamics && driver != ThermodynamicIntegration &&
      driver != ParallelThermodynamicIntegration && driver != DynamicallyCorrectedTST &&
      driver != DynamicallyCorrectedTSTFreeEnergy)
    throw std::runtime_error("BondDipoles are unsupported by this simulation type");

  if (!ff.computePolarization) return;
  // Linked pairs would otherwise polarize each other at bond distance. Check
  // the planned topology as well, before the first reaction creates a link.
  const bool crossLinks = system.crossLinks.enabled() || !system.crossLinks.empty();
  if (crossLinks || polymerization || driver == Polymerization || !system.polymerLinks.templates.empty() ||
      !system.polymerLinks.empty())
    throw std::runtime_error(std::format(
        "ComputePolarization with '{}': polarization is not supported for bonds between molecules",
        crossLinks ? "CrossLinkBonds" : "Polymerization"));
  if (system.framework && system.framework->hasMobileAtoms() && (!mobilePolarization || !ff.usesEwaldFourier()))
    throw std::runtime_error("Mobile framework polarization requires full Ewald and a driver supporting mobile sources");
  if (ff.usesEwaldFourier()) return;
  if (dynamics || driver == ParallelTemperingMolecularDynamics || driver == DynamicallyCorrectedTST)
    throw std::runtime_error("Molecular dynamics requires full Ewald for polarization forces");

  // These moves use the full Ewald trial to update the induced energy and stored fields.
  const auto check = [](const MCMoveProbabilities& moves, std::string_view owner)
  {
    using enum Move::Types;
    for (const auto move : {SwapMultiTrialCBMC, ReinsertionMultiTrialCBMC, GibbsSwapMultiTrialCBMC, GibbsSwapCBMC,
                            GibbsSwapCFCMC, GibbsSwapCBCFCMC, GibbsConventionalCFCMC, GibbsConventionalCBCFCMC,
                            DoubleBridging, IntramolecularDoubleRebridging, Pivot, PivotCBMC, Crankshaft,
                            ConcertedRotation, BeadDisplacement, BeadFlip, ReactionCBMC, ReactionCFCMC,
                            ReactionCBCFCMC, ReactionConventionalCFCMC, ReactionConventionalCBCFCMC})
      if (moves.getProbability(move) > 0.0)
        throw std::runtime_error(std::format("{} enables the '{}' move, which does not support polarization "
                                             "without full Ewald", owner, Move::moveNames[std::to_underlying(move)]));
  };
  for (const auto& component : system.components) check(component.mc_moves_probabilities, component.name);
  check(system.mc_moves_probabilities, "System");
}

InputReader::InputReader(const std::string inputFile)
{
  std::error_code pathError;
  if (!std::filesystem::is_regular_file(inputFile, pathError))
  {
    throw std::runtime_error(std::format("[Input reader]: File '{}' not found or not a regular file{}\n", inputFile,
                                         pathError ? std::format(" ({})", pathError.message()) : std::string{}));
  }

  const std::filesystem::path canonicalInput = std::filesystem::canonical(inputFile, pathError);
  inputDirectory =
      pathError ? std::filesystem::absolute(inputFile).lexically_normal().parent_path() : canonicalInput.parent_path();

  std::ifstream input(inputFile);
  if (!input)
  {
    throw std::runtime_error(std::format("[Input reader]: Failed to open file '{}'\n", inputFile));
  }

  nlohmann::basic_json<nlohmann::raspa_map> parsed_data{};

  try
  {
    parsed_data = nlohmann::json::parse(input);
  }
  catch (nlohmann::json::parse_error& ex)
  {
    throw std::runtime_error(
        std::format("[Input reader]: parse error in '{}' at byte {}\n{}\n", inputFile, ex.byte, ex.what()));
  }

  normalizeIntegerValues(parsed_data, false, "");

  validateInput(parsed_data);

  // An interval '...Every' is the divisor of 'cycle % interval': zero, which the unsigned-integer check of every
  // such key accepts, was a division by zero (SIGFPE) at the first cycle. Zero switches off the intervals
  // below; for every other one it is refused, wherever in the input it stands.
  {
    using Json = std::remove_cvref_t<decltype(parsed_data)>;
    // (The list had the first four only. For the others zero is what the code that reads them takes for 'off',
    // and for some the only way to switch off something that is on by default: an energy-bias grid that is not
    // rebuilt ('EnergyBiasRebuildEvery', 25 by default), properties that are sampled and written at the end only,
    // and the MBX logs, which are off at their default of zero. They were refused here, before they were read.)
    static const std::array<std::string, 12> zeroDisables{
        "WriteRestartEvery",           "WriteBinaryRestartEvery",   "ParallelTemperingSwapEvery",
        "LambdaExchangeEvery",         "EnergyBiasRebuildEvery",    "WriteMoleculePropertiesEvery",
        "WriteMoleculeShapeEvery",     "WriteMoleculeBackboneEvery", "WriteEndToEndACFEvery",
        "MBXFrameworkWriteEvery",      "MBXPCGLogEvery",            "MBXESPValidationEvery"};
    const std::function<void(const Json&)> checkIntervals = [&](const Json& node)
    {
      if (node.is_object())
      {
        for (const auto& [key, item] : node.items())
        {
          // (keys are matched without regard to case, as everywhere in the input)
          auto sameWord = [](std::string_view a, std::string_view b)
          {
            return a.size() == b.size() &&
                   std::equal(a.begin(), a.end(), b.begin(), [](unsigned char x, unsigned char y)
                              { return std::tolower(x) == std::tolower(y); });
          };
          const std::string_view name{key};
          const bool isInterval = name.size() >= 5uz && sameWord(name.substr(name.size() - 5uz), "Every");
          const bool mayBeZero = std::ranges::any_of(
              zeroDisables, [&](const std::string& allowed) { return sameWord(allowed, name); });
          if (isInterval && item.is_number() && item.template get<double>() == 0.0 && !mayBeZero)
          {
            throw std::runtime_error(std::format(
                "[Input reader]: '{}' must be a positive integer (an interval of 0 cycles is not an interval; leave "
                "the key out to keep the default)\n",
                key));
          }
          checkIntervals(item);
        }
      }
      else if (node.is_array())
      {
        for (const Json& item : node) checkIntervals(item);
      }
    };
    checkIntervals(parsed_data);
  }

  parseUnits(parsed_data);

  if (parsed_data.contains("SimulationType") && parsed_data["SimulationType"].is_string())
  {
    std::string simulationTypeString = parsed_data["SimulationType"].get<std::string>();
    jointTMMCStepsPerCycle = validateJointOptions(parsed_data, simulationTypeString);
    if (caseInSensStringCompare(simulationTypeString, "MonteCarlo"))
    {
      simulationType = SimulationType::MonteCarlo;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "MonteCarloTransitionMatrix"))
    {
      simulationType = SimulationType::MonteCarloTransitionMatrix;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "MolecularDynamics"))
    {
      simulationType = SimulationType::MolecularDynamics;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "Minimization"))
    {
      simulationType = SimulationType::Minimization;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ParallelTempering"))
    {
      simulationType = SimulationType::ParallelTempering;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ParallelTemperingMolecularDynamics") ||
             caseInSensStringCompare(simulationTypeString, "ReplicaExchangeMolecularDynamics") ||
             caseInSensStringCompare(simulationTypeString, "ParallelTemperingMD"))
    {
      simulationType = SimulationType::ParallelTemperingMolecularDynamics;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "MolecularDynamicsSpatialDecomposition") ||
             caseInSensStringCompare(simulationTypeString, "SpatialDecompositionMolecularDynamics") ||
             caseInSensStringCompare(simulationTypeString, "MolecularDynamicsSD"))
    {
      simulationType = SimulationType::MolecularDynamicsSpatialDecomposition;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "DynamicallyCorrectedTST") ||
             caseInSensStringCompare(simulationTypeString, "dcTST") ||
             caseInSensStringCompare(simulationTypeString, "DynamicallyCorrectedTransitionStateTheory"))
    {
      simulationType = SimulationType::DynamicallyCorrectedTST;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "DynamicallyCorrectedTSTFreeEnergy") ||
             caseInSensStringCompare(simulationTypeString, "dcTSTFreeEnergy"))
    {
      simulationType = SimulationType::DynamicallyCorrectedTSTFreeEnergy;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "Polymerization"))
    {
      simulationType = SimulationType::Polymerization;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ThermodynamicIntegration"))
    {
      simulationType = SimulationType::ThermodynamicIntegration;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ParallelThermodynamicIntegration"))
    {
      simulationType = SimulationType::ParallelThermodynamicIntegration;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "HyperParallelTempering"))
    {
      simulationType = SimulationType::HyperParallelTempering;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ReweightedHistogram"))
    {
      simulationType = SimulationType::ReweightedHistogram;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "ParallelTMMC"))
    {
      if (parsed_data.contains("JointTMMCWalkers"))
      {
        jointTMMCWalkers = parseJointGridOptions(parsed_data);
        // The parent owns no restart and launches fresh workers only.
        parsed_data["WriteBinaryRestartEvery"] = 0uz;
        // Run the joint parser, including the move and MBX checks, before dispatching the walkers.
        simulationType = SimulationType::MonteCarloTransitionMatrix;
        parseMolecularSimulations(parsed_data);
        if (systems.size() != 1 || restartFromBinary || !systems.front().tmmc.joint ||
            systems.front().components.size() != 2 || !numberOfProductionCycles || automaticEquilibration)
          throw std::invalid_argument("Joint ParallelTMMC needs one fresh, fixed-schedule binary system");
        const auto& matrix = *systems.front().tmmc.joint;
        if (matrix.numberOfComponents != 2 || !matrix.useBias ||
            !std::ranges::all_of(systems.front().components, [](const Component& c) { return c.swappable; }))
          throw std::invalid_argument("Joint ParallelTMMC requires two exchangeable axes and a shared bias");
        if (std::ranges::any_of(systems.front().components,
                                [](const Component& c) { return c.chemicalPotential.has_value(); }))
          throw std::invalid_argument("Joint ParallelTMMC does not implement ChemicalPotential");
        for (const auto& item : parsed_data.at("Components"))
          if (!item.contains("MinMacrostate") || !item.contains("MaxMacrostate"))
            throw std::invalid_argument("Set MinMacrostate and MaxMacrostate on both adsorbates");
        simulationType = SimulationType::ParallelTMMC;
      }
      else
      {
        simulationType = SimulationType::ParallelTMMC;
        parseMolecularSimulations(parsed_data);
      }
    }
    else if (caseInSensStringCompare(simulationTypeString, "EnergyEvaluation"))
    {
      simulationType = SimulationType::EnergyEvaluation;
      parseMolecularSimulations(parsed_data);
    }
    else if (caseInSensStringCompare(simulationTypeString, "NLDFT"))
    {
      simulationType = SimulationType::NLDFT;
      parseMolecularSimulations(parsed_data);
    }
    else
    {
      throw std::runtime_error(
          std::format("[Input reader]: {} not a valid simulation type", simulationTypeString, parsed_data.dump()));
    }
  }
  else
  {
    // without it nothing was read: the program ran no cycles on no systems and ended as a success
    throw std::runtime_error("[Input reader]: 'SimulationType' is missing or is not a string (\"MonteCarlo\", "
                             "\"MolecularDynamics\", ...)\n");
  }
}

void InputReader::parseFitting([[maybe_unused]] const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data) {}

void InputReader::parseMixturePrediction([[maybe_unused]] const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data)
{
}

void InputReader::parseBreakthrough([[maybe_unused]] const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data) {}

namespace
{
std::size_t unsignedSetting(const SimulationInput& input, const char* key, std::size_t fallback)
{
  if (!input.contains(key)) return fallback;
  if (!input.at(key).is_number_unsigned())
    throw std::invalid_argument(std::format("TMMC: {} must be a nonnegative integer", key));
  return input.at(key).get<std::size_t>();
}

bool biasSetting(const SimulationInput& input, const char* key, bool fallback)
{
  if (!input.contains(key)) return fallback;
  if (!input.at(key).is_boolean()) throw std::invalid_argument(std::format("TMMC: {} must be boolean", key));
  return input.at(key).get<bool>();
}

// An automatic maximum ('ComputeBET') is placed after the system exists: the key may hold "auto" or be left out, and
// until then the range has no upper end to hold the minimum or the initial population against.
void configureComponentMacrostates(System& system, const SimulationInput& input, std::size_t systemIndex,
                                   bool restartFromBinary, bool fillFromBelow = false, bool automaticMaximum = false)
{
  auto& matrix = system.tmmc;
  const auto& defaults = input.at("Systems").at(systemIndex);
  const auto& components = input.at("Components");
  const char* systemMin = "MacroStateMinimumNumberOfMolecules";
  const char* systemMax = "MacroStateMaximumNumberOfMolecules";
  const auto hasLimits = [](const auto& item)
  { return item.contains("MinMacrostate") || item.contains("MaxMacrostate"); };
  if ((defaults.contains(systemMin) && defaults.contains("MinMacrostate")) ||
      (defaults.contains(systemMax) && defaults.contains("MaxMacrostate")))
    throw std::invalid_argument("TMMC: use one system keyword for each macrostate endpoint");
  const bool allAdsorbates = defaults.contains(systemMin) || defaults.contains(systemMax) || hasLimits(defaults) ||
                             std::none_of(components.begin(), components.end(), hasLimits);
  const auto defaultMin =
      unsignedSetting(defaults, "MinMacrostate", unsignedSetting(defaults, systemMin, matrix.minMacrostate));
  const auto defaultMax =
      automaticMaximum
          ? matrix.maxMacrostate
          : unsignedSetting(defaults, "MaxMacrostate", unsignedSetting(defaults, systemMax, matrix.maxMacrostate));
  matrix.useBias = biasSetting(defaults, "MacroStateUseBias", biasSetting(input, "UseTMMCBias", true));
  std::vector<std::size_t> ids, lower, upper;
  for (std::size_t id = 0; id < system.components.size(); ++id)
  {
    const auto& item = components.at(id);
    if (system.components[id].type != Component::Type::Adsorbate)
    {
      if (hasLimits(item)) throw std::invalid_argument("TMMC: component bounds require an adsorbate");
      // The original scalar input accepts a single cation using system-level limits.
      if (system.components.size() != 1) continue;
    }
    if (!allAdsorbates && !hasLimits(item)) continue;
    const auto lo = unsignedSetting(item, "MinMacrostate", defaultMin);
    // With an automatic maximum the key of the component may hold "auto", as that of the system may: the range
    // is placed afterwards. The key of the system was skipped for it, the one of the component was still read as
    // a number, so that '"MaxMacrostate": "auto"' on the adsorbate was refused although it is what asks for the
    // automatic maximum.
    const bool automaticForComponent =
        automaticMaximum && item.contains("MaxMacrostate") && jsonIsAuto(item.at("MaxMacrostate"));
    const auto hi = automaticForComponent ? defaultMax : unsignedSetting(item, "MaxMacrostate", defaultMax);
    const auto n = system.numberOfIntegerMoleculesPerComponent[id];
    const bool emptyRange = lo > hi || hi - lo == std::numeric_limits<std::size_t>::max();
    const bool outsideRange = !restartFromBinary && ((!fillFromBelow && n < lo) || (!automaticMaximum && n > hi));
    if ((!automaticMaximum && emptyRange) || outsideRange)
      throw std::invalid_argument(
          std::format("TMMC: component {} initial population {} and macrostate bounds [{}, {}] are inconsistent",
                      system.components[id].name, n, lo, hi));
    ids.push_back(id);
    lower.push_back(lo);
    upper.push_back(hi);
  }
  if (ids.empty()) throw std::invalid_argument("TMMC requires an adsorbate macrostate");
  const auto sampleEvery = unsignedSetting(input, "SampleTMMCEvery", 1000);
  const auto writeEvery = unsignedSetting(input, "WriteTMMCEvery", 1000);
  if (!sampleEvery || !writeEvery) throw std::invalid_argument("TMMC intervals must be positive");
  if (systemIndex != 0) matrix.statisticsFileName = std::format("tmmc/tmmc_statistics.s{}.txt", systemIndex);
  if (system.components.size() == 1 || (ids.size() == 1 && ids.front() == system.tmmcComponent() &&
      (fillFromBelow || std::none_of(components.begin(), components.end(), hasLimits))))
  {
    matrix.minMacrostate = lower.front();
    matrix.maxMacrostate = upper.front();
    return;
  }

  // The collection row has one plus and one minus column per component.
  // Pair/group exchanges, reactions, and transfers between systems require other directions.
  // A joint row has no lambda coordinate. Coupled fractional states would bias both its counts and energies.
  for (const Component& component : system.components)
    if (component.fixedLambdaBin.has_value())
      throw std::invalid_argument(
          std::format("TMMC: joint macrostates cannot use LambdaBinIndex on component '{}'", component.name));

  for (const auto move : {Move::Types::IdentityChangeCBMC,
                          Move::Types::GibbsIdentityChangeCBMC,
                          Move::Types::SwapCFCMC,
                          Move::Types::SwapCBCFCMC,
                          Move::Types::VolumeChange,
                          Move::Types::AnisotropicVolumeChange,
                          Move::Types::GibbsSwapMultiTrialCBMC,
                          Move::Types::GibbsVolume,
                          Move::Types::GibbsSwapCBMC,
                          Move::Types::GibbsSwapCFCMC,
                          Move::Types::GibbsSwapCBCFCMC,
                          Move::Types::GibbsConventionalCFCMC,
                          Move::Types::GibbsConventionalCBCFCMC,
                          Move::Types::ParallelTempering,
                          Move::Types::ReactionCBMC,
                          Move::Types::ReactionConventionalCFCMC,
                          Move::Types::ReactionConventionalCBCFCMC,
                          Move::Types::ReactionCFCMC,
                          Move::Types::ReactionCBCFCMC,
                          Move::Types::PairSwap,
                          Move::Types::PairSwapCBMC,
                          Move::Types::PairSwapCFCMC,
                          Move::Types::PairSwapCBCFCMC,
                          Move::Types::GroupSwap,
                          Move::Types::GroupSwapCBMC,
                          Move::Types::GroupSwapCFCMC,
                          Move::Types::GroupSwapCBCFCMC,
                          Move::Types::WidomCFCMC,
                          Move::Types::WidomCBCFCMC})
  {
    if (system.mc_moves_probabilities.getProbability(move) > 0 ||
        std::ranges::any_of(system.components, [move](const auto& component)
                            { return component.mc_moves_probabilities.getProbability(move) > 0; }))
      throw std::invalid_argument(
          std::format("TMMC: incompatible joint macrostate move {}", Move::moveNames[std::to_underlying(move)]));
  }
  matrix.joint.emplace(lower, upper, ids, sampleEvery, writeEvery, matrix.useBias);
}

// 'LambdaBiasFileName' of a component: the file with the bias factors of its lambda, or an object that names the file
// of each lambda where the component has more than one.
//
// Every family of CFCMC moves has a lambda of its own, with its own bias and its own file in 'bias_factors'. The file
// was always read into the one of the grand-canonical swap ('lambdaGC'), which the conventional Gibbs, the pair and
// the group moves do not look at: they ran without the bias, and nothing said so.
void readLambdaBias(System& system, std::size_t componentId, const nlohmann::basic_json<nlohmann::raspa_map>& value,
                    const std::filesystem::path& inputDirectory)
{
  Component& component = system.components[componentId];
  const auto uses = [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; };

  struct Coordinate
  {
    std::string_view name;
    PropertyLambdaProbabilityHistogram* histogram;
    bool active;
  };
  // (the serial Gibbs swaps move along the lambda of the grand-canonical swap; the names are those of
  // 'ThermodynamicIntegration')
  const std::array coordinates{
      Coordinate{"CFCMC", &component.lambdaGC,
                 uses(Move::Types::SwapCFCMC) || uses(Move::Types::SwapCBCFCMC) || uses(Move::Types::WidomCFCMC) ||
                     uses(Move::Types::WidomCBCFCMC) || uses(Move::Types::GibbsSwapCFCMC) ||
                     uses(Move::Types::GibbsSwapCBCFCMC)},
      Coordinate{"CFCMC_Gibbs", &component.lambdaGibbs, component.usesGibbsConventionalCFCMC()},
      Coordinate{"CFCMC_PairSwap", &component.lambdaPairSwap,
                 system.componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC)},
      Coordinate{"CFCMC_CBMC_PairSwap", &component.lambdaPairSwapCB,
                 system.componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC)},
      Coordinate{"CFCMC_GroupSwap", &component.lambdaGroupSwap,
                 system.componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC)},
      Coordinate{"CFCMC_CBMC_GroupSwap", &component.lambdaGroupSwapCB,
                 system.componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC)}};
  std::string activeNames{};
  for (const Coordinate& coordinate : coordinates)
    if (coordinate.active) activeNames += std::format("{}'{}'", activeNames.empty() ? "" : ", ", coordinate.name);

  const auto read = [&](PropertyLambdaProbabilityHistogram& histogram, const auto& file)
  {
    if (!file.is_string())
      throw std::runtime_error(std::format("[Input reader]: component '{}': 'LambdaBiasFileName' takes the name of a "
                                           "file, {} was given\n",
                                           component.name, file.dump()));
    std::filesystem::path path = file.template get<std::string>();
    if (path.is_relative()) path = inputDirectory / path;
    path = path.lexically_normal();
    try
    {
      histogram.readBiasingFile(path);
    }
    catch (const nlohmann::json::exception& ex)
    {
      throw std::runtime_error(
          std::format("[Input reader]: error in 'LambdaBiasFileName' '{}': {}\n", path.string(), ex.what()));
    }
  };

  if (value.is_object())
  {
    if (value.empty())
      throw std::runtime_error(
          std::format("[Input reader]: component '{}': 'LambdaBiasFileName' needs at least one file, the object is "
                      "empty\n",
                      component.name));
    for (const auto& [name, file] : value.items())
    {
      const auto coordinate = std::ranges::find_if(
          coordinates, [&](const Coordinate& c) { return caseInSensStringCompare(std::string(c.name), name); });
      if (coordinate == coordinates.end() || !coordinate->active)
        throw std::runtime_error(
            std::format("[Input reader]: component '{}': 'LambdaBiasFileName' has a file for the lambda '{}', which "
                        "the component does not move along (it has: {})\n",
                        component.name, name, activeNames.empty() ? "none" : activeNames));
      read(*coordinate->histogram, file);
    }
    return;
  }

  const auto numberOfActive = std::ranges::count_if(coordinates, &Coordinate::active);
  if (numberOfActive > 1)
    throw std::runtime_error(
        std::format("[Input reader]: component '{}' moves along more than one lambda ({}): name the one that "
                    "'LambdaBiasFileName' is for, as in {{\"CFCMC\" : \"file.json\"}}\n",
                    component.name, activeNames));
  // (the fractional molecules of a reaction are counted by themselves, and not by 'hasFractionalMolecule')
  const bool followsReaction =
      system.numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz ||
      system.numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz;
  if (numberOfActive == 0 && !component.fixedLambdaBin.has_value() &&
      (component.hasFractionalMolecule || followsReaction))
    throw std::runtime_error(
        std::format("[Input reader]: component '{}' has a 'LambdaBiasFileName', but its fractional molecule follows "
                    "the lambda of a reaction (which takes no file) or of another component: give the file with the "
                    "component that has the move (the first ion of a pair, the central component of a group)\n",
                    component.name));
  // (without a lambda the file has no effect; it is still read, so that a wrong name does not wait for the moves)
  const auto active = std::ranges::find_if(coordinates, &Coordinate::active);
  read(active == coordinates.end() ? component.lambdaGC : *active->histogram, value);
}
}  // namespace

void WHAMSettings::validateTargets(bool computeBET, bool hasFramework, std::span<const double> temperatures,
                                   std::span<const double> reweightingTemperatures)
{
  if (!automaticProduction)
  {
    if (targetRelativeLoadingError || targetRelativeBETAreaError)
      throw std::runtime_error("WHAM precision targets require automatic production");
    return;
  }
  if (!targetRelativeLoadingError && !targetRelativeBETAreaError) targetRelativeLoadingError = 0.01;
  for (const auto target : {targetRelativeLoadingError, targetRelativeBETAreaError})
    if (target && (!isFiniteValue(*target) || !(*target > 0.0 && *target < 1.0)))
      throw std::runtime_error("WHAM precision targets must be finite and between zero and one");
  if (!targetRelativeBETAreaError) return;
  if (!computeBET || !hasFramework)
    throw std::runtime_error("WHAMTargetRelativeBETAreaError requires ComputeBET and a framework");
  if (temperatures.empty() ||
      (!reweightingTemperatures.empty() && !std::ranges::contains(reweightingTemperatures, temperatures.front())))
    throw std::runtime_error("WHAM BET stopping requires reweighting at the first sampled temperature");
  if (!targetRelativeLoadingError &&
      (temperatures.size() > 1uz ||
       std::ranges::any_of(reweightingTemperatures, [&](double t) { return t != temperatures.front(); })))
    throw std::runtime_error("WHAM BET-only stopping requires one temperature");
}

void InputReader::parseMolecularSimulations(const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data)
{
  std::size_t jsonNumberOfBlocks{5};
  if (parsed_data.contains("NumberOfBlocks"))
  {
    if (!parsed_data["NumberOfBlocks"].is_number_unsigned())
      throw std::runtime_error("[Input reader]: NumberOfBlocks must be an integer of at least three");
    jsonNumberOfBlocks = parsed_data["NumberOfBlocks"].get<std::size_t>();
    if (jsonNumberOfBlocks < 3) throw std::runtime_error("[Input reader]: NumberOfBlocks must be at least three");
  }
  numberOfBlocks = jsonNumberOfBlocks;

  // count number of systems
  if (!parsed_data.contains("Systems"))
  {
    throw std::runtime_error(
        std::format("[Input reader]: no system defined with keyword 'Systems' and value of array-type\n"));
  }
  std::size_t jsonNumberOfSystems = parsed_data["Systems"].size();
  if (jsonNumberOfSystems == 0)
  {
    throw std::runtime_error(std::format("[Input reader]: keyword 'Systems' has empty value of array-type\n"));
  }

  systems = std::vector<System>(jsonNumberOfSystems);

  // Read the local 'force_field.json' if present. This file will be used if no 'ForceField' keyword is specified per
  // system
  std::optional<std::string> directoryName{};
  if (parsed_data.contains("ForceField") && parsed_data["ForceField"].is_string())
  {
    directoryName = parsed_data["ForceField"].get<std::string>();
  }
  std::vector<std::optional<ForceField>> forceFields = std::vector<std::optional<ForceField>>(jsonNumberOfSystems);
  const std::optional<ForceField> standard = ForceField::readForceField(directoryName, "force_field.json");
  for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
  {
    forceFields[i] = standard;
  }

  const bool parallelTMMC = simulationType == SimulationType::ParallelTMMC;
  std::size_t jsonNumberOfLambdaBins{41};
  const bool autoLambdaBins = parsed_data.contains("NumberOfLambdaBins") && jsonIsAuto(parsed_data["NumberOfLambdaBins"]);
  if (autoLambdaBins && !parallelTMMC)
    throw std::runtime_error("[Input reader]: automatic NumberOfLambdaBins requires ParallelTMMC");
  if (autoLambdaBins) jsonNumberOfLambdaBins = 1uz;
  else if (parsed_data.contains("NumberOfLambdaBins"))
  {
    if (!parsed_data["NumberOfLambdaBins"].is_number_unsigned())
      throw std::runtime_error("[Input reader]: NumberOfLambdaBins must be a positive integer or 'auto'");
    jsonNumberOfLambdaBins = parsed_data["NumberOfLambdaBins"].get<std::size_t>();
    if (jsonNumberOfLambdaBins == 0)
    {
      throw std::runtime_error("[Input reader]: 'NumberOfLambdaBins' must be at least 1\n");
    }
  }
  numberOfLambdaBins = jsonNumberOfLambdaBins;

  // Parallel thermodynamic integration: how often (in cycles) a sweep of lambda-exchanges between
  // neighboring replicas is attempted (0 disables the exchanges)
  if (parsed_data.contains("LambdaExchangeEvery") && parsed_data["LambdaExchangeEvery"].is_number_unsigned())
  {
    lambdaExchangeEvery = parsed_data["LambdaExchangeEvery"].get<std::size_t>();
  }

  // Parallel tempering: how often (in cycles) a sweep of configuration swaps between replicas at
  // neighboring temperatures is attempted (0 disables the swaps)
  if (parsed_data.contains("ParallelTemperingSwapEvery") &&
      parsed_data["ParallelTemperingSwapEvery"].is_number_unsigned())
  {
    parallelTemperingSwapEvery = parsed_data["ParallelTemperingSwapEvery"].get<std::size_t>();
    if (parallelTMMC) tmmcSwapEvery = parallelTemperingSwapEvery;
  }

  // Reweighted histogram: sampling and analysis controls
  if (parsed_data.contains("SampleReweightingEvery") && parsed_data["SampleReweightingEvery"].is_number_unsigned())
  {
    sampleReweightingEvery = std::max(1uz, parsed_data["SampleReweightingEvery"].get<std::size_t>());
  }
  if (parsed_data.contains("ReweightingTemperatures") && parsed_data["ReweightingTemperatures"].is_array())
  {
    reweightingTemperatures = parsed_data["ReweightingTemperatures"].get<std::vector<double>>();
    if (std::ranges::any_of(reweightingTemperatures, [](double T) { return !(T > 0.0); }))
    {
      throw std::runtime_error("[Input reader]: 'ReweightingTemperatures' must all be positive [K]\n");
    }
  }

  auto parseComputeBET = [&](const std::string& key)
  {
    if (!parsed_data.contains(key)) return;
    if (!parsed_data[key].is_boolean())
    {
      throw std::runtime_error(std::format("[Input reader]: '{}' must be a boolean\n", key));
    }
    computeBET = computeBET || parsed_data[key].get<bool>();
  };
  parseComputeBET("ComputeBET");
  parseComputeBET("ComputeBTE");

  if (parsed_data.contains("ReweightingPressureRange"))
  {
    if (jsonIsAuto(parsed_data["ReweightingPressureRange"]))
    {
      if (!computeBET)
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'ReweightingPressureRange': 'auto' places the isotherm grid from a "
                        "nitrogen Henry coefficient to P0; it is only valid with 'ComputeBET': true\n"));
      }
      autoReweightingPressureRange = true;
    }
    else if (parsed_data["ReweightingPressureRange"].is_array())
    {
      std::vector<double> range = parsed_data["ReweightingPressureRange"].get<std::vector<double>>();
      if (range.size() != 2 || range[0] <= 0.0 || range[1] <= range[0])
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'ReweightingPressureRange' must be [min, max] with 0 < min < max, or "
                        "'auto' with 'ComputeBET': true\n"));
      }
      reweightingPressureRange = std::make_pair(range[0], range[1]);
    }
    else
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ReweightingPressureRange' must be [min, max] or the string 'auto'\n"));
    }
  }
  if (parsed_data.contains("ReweightingNumberOfPressures") &&
      parsed_data["ReweightingNumberOfPressures"].is_number_unsigned())
  {
    reweightingNumberOfPressures = std::max(2uz, parsed_data["ReweightingNumberOfPressures"].get<std::size_t>());
    reweightingNumberOfPressuresSpecified = true;
  }
  if (parsed_data.contains("WHAMTolerance"))
  {
    if (!parsed_data["WHAMTolerance"].is_number())
    {
      throw std::runtime_error("[Input reader]: 'WHAMTolerance' must be a positive number\n");
    }
    whamTolerance = parsed_data["WHAMTolerance"].get<double>();
    if (!isFiniteValue(whamTolerance) || !(whamTolerance > 0.0))
    {
      throw std::runtime_error("[Input reader]: 'WHAMTolerance' must be a positive finite number\n");
    }
  }
  if (parsed_data.contains("WHAMIterations"))
  {
    if (!parsed_data["WHAMIterations"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: 'WHAMIterations' must be a positive unsigned integer\n");
    }
    whamMaximumIterations = parsed_data["WHAMIterations"].get<std::size_t>();
    if (whamMaximumIterations == 0uz)
    {
      throw std::runtime_error("[Input reader]: 'WHAMIterations' must be a positive unsigned integer\n");
    }
  }
  if (parsed_data.contains("BETScoutMaximumCycles"))
  {
    if (!parsed_data["BETScoutMaximumCycles"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: 'BETScoutMaximumCycles' must be a positive unsigned integer\n");
    }
    betScoutMaximumCycles = parsed_data["BETScoutMaximumCycles"].get<std::size_t>();
    if (betScoutMaximumCycles == 0uz)
    {
      throw std::runtime_error("[Input reader]: 'BETScoutMaximumCycles' must be a positive unsigned integer\n");
    }
  }

  // Parallel TMMC: window and bias-update controls
  if (parsed_data.contains("NumberOfWindows"))
  {
    const auto& value = parsed_data["NumberOfWindows"];
    if (parallelTMMC && jsonIsAuto(value))
      tmmcAutomaticWindows = true;
    else if (value.is_number_unsigned() && value.get<std::size_t>() > 0uz)
      tmmcNumberOfWindows = value.get<std::size_t>();
    else
      throw std::runtime_error(
          "[Input reader]: 'NumberOfWindows' must be a positive integer or 'auto' for ParallelTMMC\n");
  }
  for (const char* key :
       {"TMMCMinimumWalkersPerWindow", "TMMCTargetRelativeLoadingError", "TMMCTargetRelativeBETAreaError",
        "TMMCMaximumProductionCycles", "TMMCMaximumEquilibrationCycles", "TMMCOptimizeLambda", "TMMCAdaptiveCeiling",
        "TMMCSharedBias", "TMMCBiasMethod",
        "TMMCEOSRoot", "TMMCCombinePathways", "TMMCLocalFugacity", "TMMCLocalFugacityRefinement",
        "TMMCEquilibrationLinkDrift", "TMMCEquilibrationWindowDrift", "TMMCEquilibrationBiasChange",
        "TMMCNumberOfWalkers", "TMMCAdaptiveWalkers", "TMMCTraceFractionalMolecule",
        "TMMCFractionalIdentityExchangeFraction"})
  {
    if (parsed_data.contains(key) && !parallelTMMC)
      throw std::runtime_error(std::format("[Input reader]: '{}' requires ParallelTMMC\n", key));
  }
  auto positiveCount = [&](const char* key)
  {
    const auto& value = parsed_data[key];
    if (!value.is_number_unsigned() || value.get<std::size_t>() == 0uz)
      throw std::runtime_error(std::format("[Input reader]: '{}' must be a positive integer\n", key));
    return value.get<std::size_t>();
  };
  const bool histogram = simulationType == SimulationType::ReweightedHistogram;
  for (const char* key :
       {"WHAMNumberOfPressures", "WHAMAdaptivePressureLadder", "WHAMOptimizeLambda", "WHAMLambdaBiasMethod", "WHAMEOSRoot",
        "WHAMTargetRelativeLoadingError", "WHAMTargetRelativeBETAreaError", "WHAMMaximumProductionCycles"})
    if (!histogram && parsed_data.contains(key))
      throw std::runtime_error(std::format("[Input reader]: '{}' requires ReweightedHistogram", key));
  if (histogram && parsed_data.contains("NumberOfThreads")) wham.threads = positiveCount("NumberOfThreads");
  for (auto [key, flag] : {std::pair{"WHAMAdaptivePressureLadder", &wham.adaptiveLadder},
                           std::pair{"WHAMOptimizeLambda", &wham.optimizeLambda}})
  {
    if (!parsed_data.contains(key)) continue;
    if (!parsed_data[key].is_boolean())
      throw std::runtime_error(std::format("[Input reader]: '{}' must be a boolean", key));
    *flag = parsed_data[key].get<bool>();
  }
  if (histogram && parsed_data.contains("WHAMNumberOfPressures"))
  {
    if (jsonIsAuto(parsed_data["WHAMNumberOfPressures"]))
      whamNumberOfPressures = 0uz;
    else
    {
      whamNumberOfPressures = positiveCount("WHAMNumberOfPressures");
      if (*whamNumberOfPressures < 2uz)
        throw std::runtime_error("[Input reader]: WHAMNumberOfPressures must be at least two or 'auto'");
    }
  }
  if (parsed_data.contains("WHAMLambdaBiasMethod"))
  {
    const auto& method = parsed_data["WHAMLambdaBiasMethod"];
    if (method != "TransitionMatrix" && method != "WangLandau")
      throw std::runtime_error("[Input reader]: WHAMLambdaBiasMethod must be TransitionMatrix or WangLandau");
    wham.transitionMatrixLambda = method == "TransitionMatrix";
  }
  if (parsed_data.contains("WHAMEOSRoot"))
  {
    const auto& root = parsed_data["WHAMEOSRoot"];
    if (root != "Vapor" && root != "Stable")
      throw std::runtime_error("[Input reader]: WHAMEOSRoot must be Stable or Vapor");
    wham.vaporRoot = root == "Vapor";
  }
  auto productionTarget = [&](const char* key) -> std::optional<double>
  {
    if (!parsed_data.contains(key)) return std::nullopt;
    const auto& value = parsed_data[key];
    const double target = value.is_number() ? value.get<double>() : 0.0;
    if (!isFiniteValue(target) || !(target > 0.0 && target < 1.0))
      throw std::runtime_error(std::format("[Input reader]: '{}' must be between zero and one\n", key));
    return target;
  };
  wham.targetRelativeLoadingError = productionTarget("WHAMTargetRelativeLoadingError");
  wham.targetRelativeBETAreaError = productionTarget("WHAMTargetRelativeBETAreaError");
  if (parsed_data.contains("TMMCNumberOfWalkers"))
  {
    if (!tmmcAutomaticWindows)
      throw std::runtime_error("[Input reader]: TMMCNumberOfWalkers requires automatic windows");
    tmmcAutomaticWalkers = jsonIsAuto(parsed_data["TMMCNumberOfWalkers"]);
    if (!tmmcAutomaticWalkers) tmmcNumberOfWalkers = positiveCount("TMMCNumberOfWalkers");
  }
  if (parsed_data.contains("TMMCTraceFractionalMolecule"))
  {
    const auto& value = parsed_data["TMMCTraceFractionalMolecule"];
    if (!value.is_boolean()) throw std::runtime_error("[Input reader]: TMMCTraceFractionalMolecule must be a boolean");
    tmmcTraceFractionalMolecule = value.get<bool>();
  }
  if (parsed_data.contains("TMMCFractionalIdentityExchangeFraction"))
  {
    const auto& value = parsed_data["TMMCFractionalIdentityExchangeFraction"];
    if (!value.is_number() || !(value.get<double>() >= 0.0 && value.get<double>() <= 1.0))
      throw std::runtime_error("[Input reader]: TMMCFractionalIdentityExchangeFraction must be between zero and one");
    tmmcFractionalIdentityExchangeFraction = value.get<double>();
  }
  if (parsed_data.contains("TMMCAdaptiveWalkers"))
  {
    if (!parsed_data["TMMCAdaptiveWalkers"].is_boolean())
      throw std::runtime_error("[Input reader]: TMMCAdaptiveWalkers must be a boolean");
    tmmcAdaptiveWalkers = parsed_data["TMMCAdaptiveWalkers"].get<bool>();
  }
  if (parallelTMMC && parsed_data.contains("NumberOfThreads"))
  {
    positiveCount("NumberOfThreads");
    tmmcExplicitThreadCount = true;
  }
  if (parsed_data.contains("TMMCMinimumWalkersPerWindow"))
    tmmcMinimumWalkersPerWindow = positiveCount("TMMCMinimumWalkersPerWindow");
  tmmcTargetRelativeLoadingError = productionTarget("TMMCTargetRelativeLoadingError");
  tmmcTargetRelativeBETAreaError = productionTarget("TMMCTargetRelativeBETAreaError");
  if (!tmmcTargetRelativeLoadingError && !tmmcTargetRelativeBETAreaError) tmmcTargetRelativeLoadingError = 0.01;
  std::optional<bool> sharedBias;
  if (parsed_data.contains("TMMCSharedBias"))
  {
    if (!parsed_data["TMMCSharedBias"].is_boolean())
      throw std::runtime_error("[Input reader]: 'TMMCSharedBias' must be a boolean\n");
    sharedBias = parsed_data["TMMCSharedBias"].get<bool>();
  }
  if (parsed_data.contains("TMMCCombinePathways"))
  {
    const auto& enabled = parsed_data["TMMCCombinePathways"];
    if (!enabled.is_boolean()) throw std::runtime_error("[Input reader]: TMMCCombinePathways must be a boolean\n");
    tmmcCombinePathways = enabled.get<bool>();
  }
  if (parsed_data.contains("TMMCLocalFugacity"))
  {
    if (!parsed_data["TMMCLocalFugacity"].is_boolean())
      throw std::runtime_error("[Input reader]: TMMCLocalFugacity must be a boolean\n");
    tmmcLocalFugacity = parsed_data["TMMCLocalFugacity"].get<bool>();
  }
  if (parsed_data.contains("NumberOfEquilibrationCycles"))
  {
    const auto& value = parsed_data["NumberOfEquilibrationCycles"];
    if (value.is_number_unsigned())
    {
      numberOfEquilibrationCycles = value.get<std::size_t>();
      // The restart file knows whether the equilibration is automatic. The number is then its new limit, and the
      // options that require an automatic equilibration stay valid.
      const auto restart = parsed_data.find("RestartFromBinaryFile");
      if (simulationType == SimulationType::ParallelTMMC && tmmcAutomaticWindows && restart != parsed_data.end() &&
          restart->is_boolean() && restart->get<bool>())
        automaticEquilibration = true;
    }
    else if (jsonIsAuto(value))
    {
      if (simulationType != SimulationType::MonteCarlo && simulationType != SimulationType::ReweightedHistogram &&
          simulationType != SimulationType::ParallelTMMC)
      {
        throw std::runtime_error(
            "[Input reader]: 'NumberOfEquilibrationCycles' 'auto' is supported for 'SimulationType' 'MonteCarlo', "
            "'ReweightedHistogram' and 'ParallelTMMC' only\n");
      }
      automaticEquilibration = true;
      numberOfEquilibrationCycles = automaticEquilibrationLimit;
      // The limit of ParallelTMMC is an input option, as the one of its production is. With a restart file a larger
      // limit continues an equilibration that ended at its limit ('extendEquilibration').
      if (simulationType == SimulationType::ParallelTMMC)
        numberOfEquilibrationCycles = parsed_data.contains("TMMCMaximumEquilibrationCycles")
                                          ? positiveCount("TMMCMaximumEquilibrationCycles")
                                          : tmmcAutomaticEquilibrationLimit;
    }
    else
    {
      throw std::runtime_error(
          "[Input reader]: 'NumberOfEquilibrationCycles' must be a non-negative integer or 'auto'\n");
    }
  }
  // A number of cycles is itself the limit, also the number that replaces the limit of a restart file.
  if (parsed_data.contains("TMMCMaximumEquilibrationCycles") &&
      !(parsed_data.contains("NumberOfEquilibrationCycles") && jsonIsAuto(parsed_data["NumberOfEquilibrationCycles"])))
    throw std::runtime_error(
        "[Input reader]: 'TMMCMaximumEquilibrationCycles' requires 'NumberOfEquilibrationCycles' : 'auto'\n");

  std::optional<bool> hybridTM;
  if (parsed_data.contains("TMMCBiasMethod"))
  {
    const auto& method = parsed_data["TMMCBiasMethod"];
    if (method != "HybridTM" && method != "WangLandau")
      throw std::runtime_error("[Input reader]: TMMCBiasMethod must be HybridTM or WangLandau\n");
    hybridTM = method == "HybridTM";
  }
  tmmcHybridTM = resolveHybridTM(tmmcAutomaticWindows, automaticEquilibration, sharedBias, hybridTM);
  tmmcSharedBias = sharedBias.value_or(tmmcHybridTM);
  auto readTolerance = [&](const char* key, double& tolerance)
  {
    if (!parsed_data.contains(key)) return;
    if (!tmmcHybridTM)
      throw std::runtime_error(std::format("[Input reader]: '{}' requires HybridTM\n", key));
    if (!parsed_data[key].is_number())
      throw std::runtime_error(std::format("[Input reader]: '{}' must be a positive finite number\n", key));
    tolerance = parsed_data[key].get<double>();
  };
  readTolerance("TMMCEquilibrationWindowDrift", tmmcRefinementTolerances.windowDrift);
  tmmcRefinementTolerances.linkDrift = tmmcRefinementTolerances.windowDrift;
  readTolerance("TMMCEquilibrationLinkDrift", tmmcRefinementTolerances.linkDrift);
  readTolerance("TMMCEquilibrationBiasChange", tmmcRefinementTolerances.biasChange);
  tmmcRefinementTolerances.validate();
  if (parsed_data.contains("TMMCLocalFugacityRefinement"))
  {
    const auto& enabled = parsed_data["TMMCLocalFugacityRefinement"];
    if (!enabled.is_boolean())
      throw std::runtime_error("[Input reader]: TMMCLocalFugacityRefinement must be a boolean\n");
    tmmcLocalFugacityRefinement = enabled.get<bool>();
    if (tmmcLocalFugacityRefinement && !tmmcHybridTM)
      throw std::runtime_error("[Input reader]: TMMCLocalFugacityRefinement requires HybridTM\n");
  }
  if (parsed_data.contains("TMMCEOSRoot"))
  {
    const auto& root = parsed_data["TMMCEOSRoot"];
    if (root != "Stable" && root != "Vapor")
      throw std::runtime_error("[Input reader]: TMMCEOSRoot must be Stable or Vapor\n");
    tmmcVaporRoot = root == "Vapor";
  }
  if (parsed_data.contains("TMMCAdaptiveCeiling"))
  {
    if (!parsed_data["TMMCAdaptiveCeiling"].is_boolean())
      throw std::runtime_error("[Input reader]: 'TMMCAdaptiveCeiling' must be a boolean\n");
    tmmcAdaptiveCeiling = parsed_data["TMMCAdaptiveCeiling"].get<bool>();
  }
  if (parsed_data.contains("TMMCOptimizeLambda"))
  {
    if (!parsed_data["TMMCOptimizeLambda"].is_boolean())
      throw std::runtime_error("[Input reader]: 'TMMCOptimizeLambda' must be a boolean\n");
    tmmcOptimizeLambda = parsed_data["TMMCOptimizeLambda"].get<bool>();
  }
  if (parsed_data.contains("TMMCUpdateEvery"))
  {
    // a value of another type (a negative number, 1e5, a string) was skipped without a word, and the run kept
    // the default interval
    if (!parsed_data["TMMCUpdateEvery"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: 'TMMCUpdateEvery' must be a positive unsigned integer\n");
    }
    tmmcUpdateEvery = std::max(1uz, parsed_data["TMMCUpdateEvery"].get<std::size_t>());
    tmmcUpdateEveryGiven = true;
  }
  if (parsed_data.contains("TMMCWangLandauTarget") && simulationType != SimulationType::ParallelTMMC)
  {
    throw std::runtime_error(
        "[Input reader]: 'TMMCWangLandauTarget' is only used with 'SimulationType' 'ParallelTMMC'\n");
  }
  if (parsed_data.contains("TMMCWangLandauTarget"))
  {
    // (the schedule stops halving the step at 1e-6: a smaller target is never reached)
    const auto& value = parsed_data["TMMCWangLandauTarget"];
    if (!value.is_number() || !(value.get<double>() >= 1.0e-6) || !(value.get<double>() < 1.0))
    {
      throw std::runtime_error("[Input reader]: 'TMMCWangLandauTarget' must be a number from 1e-6 up to 1\n");
    }
    tmmcWangLandauTarget = value.get<double>();
  }

  // NLDFT: grid / orientation / backend controls
  if (parsed_data.contains("NumberOfOrientations") && parsed_data["NumberOfOrientations"].is_number_unsigned())
  {
    nldftNumberOfOrientations = parsed_data["NumberOfOrientations"].get<std::size_t>();
  }
  if (parsed_data.contains("UseGPU") && parsed_data["UseGPU"].is_boolean())
  {
    nldftUseGPU = parsed_data["UseGPU"].get<bool>();
  }
  if (parsed_data.contains("NLDFTUseElectrostatics") && parsed_data["NLDFTUseElectrostatics"].is_boolean())
  {
    nldftUseElectrostatics = parsed_data["NLDFTUseElectrostatics"].get<bool>();
  }
  if (parsed_data.contains("NLDFTRelativePrecision") && parsed_data["NLDFTRelativePrecision"].is_number())
  {
    nldftRelativePrecision = parsed_data["NLDFTRelativePrecision"].get<double>();
  }
  if (parsed_data.contains("NLDFTGridSize"))
  {
    if (parsed_data["NLDFTGridSize"].is_array() && parsed_data["NLDFTGridSize"].size() == 3)
    {
      nldftGridSize = uint3(parsed_data["NLDFTGridSize"][0].get<std::size_t>(),
                            parsed_data["NLDFTGridSize"][1].get<std::size_t>(),
                            parsed_data["NLDFTGridSize"][2].get<std::size_t>());
    }
    else if (parsed_data["NLDFTGridSize"].is_number_unsigned())
    {
      const std::size_t n = parsed_data["NLDFTGridSize"].get<std::size_t>();
      nldftGridSize = uint3(n, n, n);
    }
    else
    {
      throw std::runtime_error(
          "[Input reader]: 'NLDFTGridSize' must be an unsigned integer or an array of three unsigned integers\n");
    }
  }

  if (parsed_data.contains("RestartFromBinaryFile"))
  {
    if (!parsed_data["RestartFromBinaryFile"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: RestartFromBinaryFile must be a boolean");
    }
    restartFromBinary = parsed_data["RestartFromBinaryFile"].get<bool>();
  }

  if (parsed_data.contains("BinaryRestartFileName"))
  {
    if (!parsed_data["BinaryRestartFileName"].is_string())
    {
      throw std::runtime_error("[Input reader]: BinaryRestartFileName must be a string");
    }
    restartFromBinaryFileName = parsed_data["BinaryRestartFileName"].get<std::string>();
  }

  if (parsed_data.contains("RandomSeed") && parsed_data["RandomSeed"].is_number_unsigned())
  {
    randomSeed = parsed_data["RandomSeed"].get<unsigned long long>();
  }

  if (parsed_data.contains("NumberOfProductionCycles"))
  {
    const auto& value = parsed_data["NumberOfProductionCycles"];
    if (value.is_number_unsigned())
      numberOfProductionCycles = value.get<std::size_t>();
    else if (histogram && jsonIsAuto(value))
    {
      wham.automaticProduction = true;
      numberOfProductionCycles =
          parsed_data.contains("WHAMMaximumProductionCycles") ? positiveCount("WHAMMaximumProductionCycles") : 100000uz;
    }
    else if (parallelTMMC && jsonIsAuto(value))
    {
      tmmcAutomaticProduction = true;
      numberOfProductionCycles = parsed_data.contains("TMMCMaximumProductionCycles")
                                     ? positiveCount("TMMCMaximumProductionCycles")
                                     : 1000000uz;
    }
    else
      throw std::runtime_error(
          "[Input reader]: 'NumberOfProductionCycles' must be a non-negative integer or 'auto' for ParallelTMMC or "
          "ReweightedHistogram\n");
  }
  if (wham.automaticProduction && numberOfProductionCycles / numberOfBlocks < 2uz)
    throw std::runtime_error("[Input reader]: WHAMMaximumProductionCycles must allow at least two cycles per block");
  if (!wham.automaticProduction && parsed_data.contains("WHAMMaximumProductionCycles"))
    throw std::runtime_error("[Input reader]: WHAM production limits require automatic production");
  if (!tmmcAutomaticProduction &&
      (parsed_data.contains("TMMCMaximumProductionCycles") || parsed_data.contains("TMMCTargetRelativeLoadingError") ||
       tmmcTargetRelativeBETAreaError))
    throw std::runtime_error("[Input reader]: TMMC production limits and error targets require automatic production");
  if (tmmcTargetRelativeBETAreaError && numberOfProductionCycles / numberOfBlocks < 2uz)
    throw std::runtime_error("[Input reader]: TMMC BET stopping requires at least two cycles per block");

  if (parsed_data.contains("NumberOfPreInitializationCycles") &&
      parsed_data["NumberOfPreInitializationCycles"].is_number_unsigned())
  {
    numberOfPreInitializationCycles = parsed_data["NumberOfPreInitializationCycles"].get<std::size_t>();
  }

  if (parsed_data.contains("NumberOfInitializationCycles") &&
      parsed_data["NumberOfInitializationCycles"].is_number_unsigned())
  {
    numberOfInitializationCycles = parsed_data["NumberOfInitializationCycles"].get<std::size_t>();
  }

  if (parsed_data.contains("PrintEvery") && parsed_data["PrintEvery"].is_number_unsigned())
  {
    printEvery = parsed_data["PrintEvery"].get<std::size_t>();
  }
  minimizationOptions.printEvery = printEvery;

  if (parsed_data.contains("WriteRestartEvery"))
  {
    if (!parsed_data["WriteRestartEvery"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: WriteRestartEvery must be a non-negative unsigned integer");
    }
    writeRestartEvery = parsed_data["WriteRestartEvery"].get<std::size_t>();
  }

  if (parsed_data.contains("PrintMoveStatistics"))
  {
    if (!parsed_data["PrintMoveStatistics"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: PrintMoveStatistics must be a boolean (true/false)\n");
    }
    printMoveStatistics = parsed_data["PrintMoveStatistics"].get<bool>();
  }

  if (parsed_data.contains("MaximumNumberOfMinimizationSteps"))
  {
    if (!parsed_data["MaximumNumberOfMinimizationSteps"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: MaximumNumberOfMinimizationSteps must be a positive unsigned integer");
    }
    minimizationOptions.maximumNumberOfSteps = parsed_data["MaximumNumberOfMinimizationSteps"].get<std::size_t>();
  }
  auto parseMinimizationNumber = [&](const char* key, double& value)
  {
    if (!parsed_data.contains(key))
    {
      return;
    }
    if (!parsed_data[key].is_number())
    {
      throw std::runtime_error(std::format("[Input reader]: {} must be a finite number", key));
    }
    value = parsed_data[key].get<double>();
    if (!isFiniteValue(value))
    {
      throw std::runtime_error(std::format("[Input reader]: {} must be finite", key));
    }
  };
  parseMinimizationNumber("MaximumStepLength", minimizationOptions.maximumStepLength);
  parseMinimizationNumber("MaximumCellStepLength", minimizationOptions.maximumCellStepLength);
  parseMinimizationNumber("RMSGradientTolerance", minimizationOptions.rmsGradientTolerance);
  parseMinimizationNumber("MaxGradientTolerance", minimizationOptions.maxGradientTolerance);
  parseMinimizationNumber("MinimizationConvergenceFactor", minimizationOptions.convergenceFactor);
  parseMinimizationNumber("MinimumEigenvalue", minimizationOptions.minimumEigenvalue);
  parseMinimizationNumber("ElasticEigenvalueTolerance", minimizationOptions.elasticEigenvalueTolerance);

  if (parsed_data.contains("ComputeElasticConstants"))
  {
    if (!parsed_data["ComputeElasticConstants"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: ComputeElasticConstants must be a boolean");
    }
    minimizationOptions.computeElasticConstants = parsed_data["ComputeElasticConstants"].get<bool>();
  }

  if (parsed_data.contains("ComputeNormalModes"))
  {
    if (!parsed_data["ComputeNormalModes"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: ComputeNormalModes must be a boolean");
    }
    minimizationOptions.computeNormalModes = parsed_data["ComputeNormalModes"].get<bool>();
  }

  if (parsed_data.contains("NormalModeMovies"))
  {
    if (!parsed_data["NormalModeMovies"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: NormalModeMovies must be a boolean");
    }
    minimizationOptions.normalModeMovies = parsed_data["NormalModeMovies"].get<bool>();
  }

  if (parsed_data.contains("NormalModeMoviePeriods"))
  {
    if (!parsed_data["NormalModeMoviePeriods"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: NormalModeMoviePeriods must be a positive unsigned integer");
    }
    minimizationOptions.normalModeMoviePeriods = parsed_data["NormalModeMoviePeriods"].get<std::size_t>();
  }

  if (parsed_data.contains("NormalModeMoviePointsPerPeriod"))
  {
    if (!parsed_data["NormalModeMoviePointsPerPeriod"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: NormalModeMoviePointsPerPeriod must be a positive unsigned integer");
    }
    minimizationOptions.normalModeMoviePointsPerPeriod =
        parsed_data["NormalModeMoviePointsPerPeriod"].get<std::size_t>();
  }

  parseMinimizationNumber("NormalModeMovieAmplitude", minimizationOptions.normalModeMovieAmplitude);

  if (minimizationOptions.normalModeMovies &&
      (minimizationOptions.normalModeMoviePeriods == 0 || minimizationOptions.normalModeMoviePointsPerPeriod == 0 ||
       minimizationOptions.normalModeMovieAmplitude <= 0.0))
  {
    throw std::runtime_error(
        "[Input reader]: NormalModeMoviePeriods and NormalModeMoviePointsPerPeriod must be positive and "
        "NormalModeMovieAmplitude must be positive");
  }

  if (parsed_data.contains("ComputePhononDispersion"))
  {
    if (!parsed_data["ComputePhononDispersion"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: ComputePhononDispersion must be a boolean");
    }
    minimizationOptions.computePhononDispersion = parsed_data["ComputePhononDispersion"].get<bool>();
  }

  if (parsed_data.contains("PhononDispersionPointsPerSegment"))
  {
    if (!parsed_data["PhononDispersionPointsPerSegment"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: PhononDispersionPointsPerSegment must be a positive unsigned integer");
    }
    minimizationOptions.phononDispersionPointsPerSegment =
        parsed_data["PhononDispersionPointsPerSegment"].get<std::size_t>();
  }

  if (parsed_data.contains("PhononUsePrimitiveCell"))
  {
    if (!parsed_data["PhononUsePrimitiveCell"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: PhononUsePrimitiveCell must be a boolean");
    }
    minimizationOptions.phononUsePrimitiveCell = parsed_data["PhononUsePrimitiveCell"].get<bool>();
  }

  if (parsed_data.contains("ComputePhononDensityOfStates"))
  {
    if (!parsed_data["ComputePhononDensityOfStates"].is_boolean())
    {
      throw std::runtime_error("[Input reader]: ComputePhononDensityOfStates must be a boolean");
    }
    minimizationOptions.computePhononDensityOfStates = parsed_data["ComputePhononDensityOfStates"].get<bool>();
  }

  if (parsed_data.contains("PhononDOSMesh"))
  {
    const auto& meshData = parsed_data["PhononDOSMesh"];
    if (!meshData.is_array() || meshData.size() != 3 ||
        !std::ranges::all_of(meshData, [](const auto& value) { return value.is_number_unsigned(); }))
    {
      throw std::runtime_error("[Input reader]: PhononDOSMesh must be an array of 3 positive integers");
    }
    const int n1 = static_cast<int>(meshData[0].template get<std::size_t>());
    const int n2 = static_cast<int>(meshData[1].template get<std::size_t>());
    const int n3 = static_cast<int>(meshData[2].template get<std::size_t>());
    if (n1 < 1 || n2 < 1 || n3 < 1)
    {
      throw std::runtime_error("[Input reader]: PhononDOSMesh entries must be >= 1");
    }
    minimizationOptions.phononDOSMesh = int3(n1, n2, n3);
  }

  if (parsed_data.contains("PhononDOSNumberOfBins"))
  {
    if (!parsed_data["PhononDOSNumberOfBins"].is_number_unsigned())
    {
      throw std::runtime_error("[Input reader]: PhononDOSNumberOfBins must be a positive unsigned integer");
    }
    minimizationOptions.phononDOSNumberOfBins = parsed_data["PhononDOSNumberOfBins"].get<std::size_t>();
  }

  if (parsed_data.contains("PhononDOSBroadening"))
  {
    if (!parsed_data["PhononDOSBroadening"].is_number())
    {
      throw std::runtime_error("[Input reader]: PhononDOSBroadening must be a number");
    }
    minimizationOptions.phononDOSBroadening = parsed_data["PhononDOSBroadening"].get<double>();
    // (zero or below stands for one bin width; a value that is not finite is none)
    if (!isFiniteValue(minimizationOptions.phononDOSBroadening))
    {
      throw std::runtime_error("[Input reader]: PhononDOSBroadening must be finite");
    }
  }

  if (parsed_data.contains("PhononDispersionPath"))
  {
    // A band-structure path is a JSON array of nodes. Each node is either a bare [kx, ky, kz] array or an
    // object {"Label": "...", "kPoint": [kx, ky, kz]} of fractional reciprocal-lattice coordinates.
    const auto& pathData = parsed_data["PhononDispersionPath"];
    if (!pathData.is_array())
    {
      throw std::runtime_error("[Input reader]: PhononDispersionPath must be an array of k-point nodes");
    }
    const auto parseKPoint = [](const auto& coordinates) -> double3
    {
      if (!coordinates.is_array() || coordinates.size() != 3 ||
          !std::ranges::all_of(coordinates, [](const auto& value) { return value.is_number(); }))
      {
        throw std::runtime_error("[Input reader]: PhononDispersionPath k-point must be 3 finite numbers");
      }
      return double3(coordinates[0].template get<double>(), coordinates[1].template get<double>(),
                     coordinates[2].template get<double>());
    };

    std::vector<PhononPathNode> nodes;
    for (const auto& nodeData : pathData)
    {
      PhononPathNode node{};
      if (nodeData.is_array())
      {
        node.kPoint = parseKPoint(nodeData);
      }
      else if (nodeData.is_object())
      {
        if (nodeData.contains("Label"))
        {
          if (!nodeData["Label"].is_string())
          {
            throw std::runtime_error("[Input reader]: PhononDispersionPath node 'Label' must be a string");
          }
          node.label = nodeData["Label"].template get<std::string>();
        }
        if (!nodeData.contains("kPoint"))
        {
          throw std::runtime_error("[Input reader]: PhononDispersionPath object node requires a 'kPoint' array");
        }
        node.kPoint = parseKPoint(nodeData["kPoint"]);
      }
      else
      {
        throw std::runtime_error(
            "[Input reader]: PhononDispersionPath node must be a [kx, ky, kz] array or an object with 'kPoint'");
      }
      nodes.push_back(std::move(node));
    }
    minimizationOptions.phononDispersionPath = std::move(nodes);
  }

  if (minimizationOptions.computePhononDispersion && minimizationOptions.phononDispersionPointsPerSegment == 0)
  {
    throw std::runtime_error("[Input reader]: PhononDispersionPointsPerSegment must be positive");
  }

  if (minimizationOptions.maximumNumberOfSteps == 0 || minimizationOptions.maximumStepLength <= 0.0 ||
      minimizationOptions.maximumCellStepLength <= 0.0 || minimizationOptions.rmsGradientTolerance <= 0.0 ||
      minimizationOptions.maxGradientTolerance <= 0.0 || minimizationOptions.minimumEigenvalue <= 0.0 ||
      minimizationOptions.elasticEigenvalueTolerance <= 0.0 || minimizationOptions.convergenceFactor < 0.0)
  {
    throw std::runtime_error(
        "[Input reader]: minimization limits and tolerances must be positive and convergence factor non-negative");
  }

  if (parsed_data.contains("WriteBinaryRestartEvery") && parsed_data["WriteBinaryRestartEvery"].is_number_unsigned())
  {
    writeBinaryRestartEvery = parsed_data["WriteBinaryRestartEvery"].get<std::size_t>();
  }

  if (parsed_data.contains("RescaleWangLandauEvery") && parsed_data["RescaleWangLandauEvery"].is_number_unsigned())
  {
    rescaleWangLandauEvery = parsed_data["RescaleWangLandauEvery"].get<std::size_t>();
  }

  if (parsed_data.contains("OptimizeMCMovesEvery") && parsed_data["OptimizeMCMovesEvery"].is_number_unsigned())
  {
    optimizeMCMovesEvery = parsed_data["OptimizeMCMovesEvery"].get<std::size_t>();
  }

  if (parsed_data.contains("ThreadingType") && parsed_data["ThreadingType"].is_string())
  {
    std::string threadingTypeString = parsed_data["ThreadingType"].get<std::string>();
    if (caseInSensStringCompare(threadingTypeString, "Serial"))
    {
      threadingType = ThreadPool::ThreadingType::Serial;
    }
    else if (caseInSensStringCompare(threadingTypeString, "ThreadPool"))
    {
      threadingType = ThreadPool::ThreadingType::ThreadPool;
    }
    else
    {
      // (a type that is neither was passed over, and the run went on with the default)
      throw std::runtime_error(std::format(
          "[Input reader]: 'ThreadingType' must be 'Serial' or 'ThreadPool', got '{}'\n", threadingTypeString));
    }
  }

  if (parsed_data.contains("NumberOfThreads") && parsed_data["NumberOfThreads"].is_number_unsigned())
  {
    numberOfThreads = parsed_data["NumberOfThreads"].get<std::size_t>();
    // The number of threads decides the type where none is given. A type that is given stands: it was
    // overwritten here, so that 'Serial' with a number of threads above one ran on the pool all the same.
    if (!(parsed_data.contains("ThreadingType") && parsed_data["ThreadingType"].is_string()))
    {
      if (numberOfThreads > 1)
        threadingType = ThreadPool::ThreadingType::ThreadPool;
      else
        threadingType = ThreadPool::ThreadingType::Serial;
    }
  }

  // Spatial-decomposition MD engine ('SimulationType': 'MolecularDynamicsSpatialDecomposition'): the thread count
  // is the number of sub-domains, the remaining keys tune the neighbour lists and the particle-mesh Ewald sum
  spatialDecompositionSettings.numberOfThreads = std::max<std::size_t>(1, numberOfThreads);
  if (parsed_data.contains("VerletSkin"))
  {
    if (!parsed_data["VerletSkin"].is_number())
    {
      throw std::runtime_error(std::format("[Input reader]: 'VerletSkin' must be a number [Angstrom]\n"));
    }
    spatialDecompositionSettings.verletSkin = parsed_data["VerletSkin"].get<double>();
    if (spatialDecompositionSettings.verletSkin < 0.0)
    {
      throw std::runtime_error(std::format("[Input reader]: 'VerletSkin' must be non-negative, {} was given\n",
                                           spatialDecompositionSettings.verletSkin));
    }
  }
  if (parsed_data.contains("PPPMMeshSpacing"))
  {
    if (!parsed_data["PPPMMeshSpacing"].is_number())
    {
      throw std::runtime_error(std::format("[Input reader]: 'PPPMMeshSpacing' must be a number [Angstrom]\n"));
    }
    spatialDecompositionSettings.meshSpacing = parsed_data["PPPMMeshSpacing"].get<double>();
    if (!(spatialDecompositionSettings.meshSpacing > 0.0))
    {
      throw std::runtime_error(std::format("[Input reader]: 'PPPMMeshSpacing' must be positive, {} was given\n",
                                           spatialDecompositionSettings.meshSpacing));
    }
  }
  if (parsed_data.contains("PPPMInterpolationOrder"))
  {
    if (!parsed_data["PPPMInterpolationOrder"].is_number_unsigned())
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'PPPMInterpolationOrder' must be an unsigned integer (3 to 7)\n"));
    }
    spatialDecompositionSettings.interpolationOrder = parsed_data["PPPMInterpolationOrder"].get<std::size_t>();
    if (spatialDecompositionSettings.interpolationOrder < 3 || spatialDecompositionSettings.interpolationOrder > 7)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'PPPMInterpolationOrder' must be between 3 and 7, {} was given\n",
                      spatialDecompositionSettings.interpolationOrder));
    }
  }
  if (parsed_data.contains("PruneSkin"))
  {
    if (!parsed_data["PruneSkin"].is_number())
    {
      throw std::runtime_error(std::format("[Input reader]: 'PruneSkin' must be a number [Angstrom]\n"));
    }
    spatialDecompositionSettings.pruneSkin = parsed_data["PruneSkin"].get<double>();
    if (spatialDecompositionSettings.pruneSkin < 0.0)
    {
      throw std::runtime_error(std::format("[Input reader]: 'PruneSkin' must be non-negative\n"));
    }
  }
  if (parsed_data.contains("PairPrecision"))
  {
    if (!parsed_data["PairPrecision"].is_string())
    {
      throw std::runtime_error(std::format("[Input reader]: 'PairPrecision' must be a string ('Double' or 'Mixed')\n"));
    }
    std::string precision = parsed_data["PairPrecision"].get<std::string>();
    std::transform(precision.begin(), precision.end(), precision.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (precision == "double")
    {
      spatialDecompositionSettings.pairPrecision = PairPrecision::Double;
    }
    else if (precision == "mixed" || precision == "single" || precision == "float")
    {
      spatialDecompositionSettings.pairPrecision = PairPrecision::Mixed;
    }
    else
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'PairPrecision' must be 'Double' or 'Mixed', '{}' was given\n",
                      parsed_data["PairPrecision"].get<std::string>()));
    }
  }
  if (parsed_data.contains("PairDevice"))
  {
    if (!parsed_data["PairDevice"].is_string())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'PairDevice' must be a string ('CPU', 'OpenCL', 'Metal', 'CUDA' or 'GPU')\n"));
    }
    std::string device = parsed_data["PairDevice"].get<std::string>();
    std::transform(device.begin(), device.end(), device.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (device == "cpu")
    {
      spatialDecompositionSettings.pairDevice = PairDevice::CPU;
    }
    else if (device == "opencl")
    {
      spatialDecompositionSettings.pairDevice = PairDevice::OpenCL;
    }
    else if (device == "metal")
    {
      spatialDecompositionSettings.pairDevice = PairDevice::Metal;
    }
    else if (device == "cuda")
    {
      spatialDecompositionSettings.pairDevice = PairDevice::CUDA;
    }
    else if (device == "gpu")
    {
      // the native backend of the platform: Metal on macOS; elsewhere CUDA when an NVIDIA device with the CUDA
      // libraries is present, OpenCL otherwise
#ifdef __APPLE__
      spatialDecompositionSettings.pairDevice = PairDevice::Metal;
#else
      spatialDecompositionSettings.pairDevice =
          DeviceStep::available(PairDevice::CUDA) ? PairDevice::CUDA : PairDevice::OpenCL;
#endif
    }
    else
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'PairDevice' must be 'CPU', 'OpenCL', 'Metal', 'CUDA' or 'GPU', '{}' was given\n",
          parsed_data["PairDevice"].get<std::string>()));
    }
  }
  if (parsed_data.contains("CBMCDevice"))
  {
    if (!parsed_data["CBMCDevice"].is_string())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'CBMCDevice' must be a string ('CPU', 'OpenCL', 'Metal', 'CUDA' or 'GPU')\n"));
    }
    std::string device = parsed_data["CBMCDevice"].get<std::string>();
    std::transform(device.begin(), device.end(), device.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (device == "cpu")
    {
      cbmcDevice = PairDevice::CPU;
    }
    else if (device == "opencl")
    {
      cbmcDevice = PairDevice::OpenCL;
    }
    else if (device == "metal")
    {
      cbmcDevice = PairDevice::Metal;
    }
    else if (device == "cuda")
    {
      cbmcDevice = PairDevice::CUDA;
    }
    else if (device == "gpu")
    {
#ifdef __APPLE__
      cbmcDevice = PairDevice::Metal;
#else
      cbmcDevice = DeviceStep::available(PairDevice::CUDA) ? PairDevice::CUDA : PairDevice::OpenCL;
#endif
    }
    else
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'CBMCDevice' must be 'CPU', 'OpenCL', 'Metal', 'CUDA' or 'GPU', '{}' was given\n",
          parsed_data["CBMCDevice"].get<std::string>()));
    }
    if (cbmcDevice != PairDevice::CPU && !DeviceStep::available(cbmcDevice))
    {
      const std::string reason = DeviceStep::unavailableReason(cbmcDevice);
      throw std::runtime_error(std::format("[Input reader]: 'CBMCDevice' is '{}' but no such device is available{}\n",
                                           pairDeviceName(cbmcDevice), reason.empty() ? "" : ": " + reason));
    }
  }
  if (parsed_data.contains("ValidateForceEngine"))
  {
    if (!parsed_data["ValidateForceEngine"].is_boolean())
      throw std::runtime_error("[Input reader]: 'ValidateForceEngine' must be a boolean\n");
    spatialDecompositionSettings.validateForceEngine = parsed_data["ValidateForceEngine"].get<bool>();
  }
  if (parsed_data.contains("Resident"))
  {
    if (!parsed_data["Resident"].is_boolean())
    {
      throw std::runtime_error(std::format("[Input reader]: 'Resident' must be a boolean\n"));
    }
    spatialDecompositionSettings.resident = parsed_data["Resident"].get<bool>();
  }
  if (parsed_data.contains("DomainGrid"))
  {
    const nlohmann::json& grid = parsed_data["DomainGrid"];
    if (!grid.is_array() || grid.size() != 3 || !grid[0].is_number_unsigned() || !grid[1].is_number_unsigned() ||
        !grid[2].is_number_unsigned())
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'DomainGrid' must be an array of three positive integers [nx, ny, nz]\n"));
    }
    int3 domainGrid(grid[0].get<std::int32_t>(), grid[1].get<std::int32_t>(), grid[2].get<std::int32_t>());
    if (domainGrid.x < 1 || domainGrid.y < 1 || domainGrid.z < 1 ||
        static_cast<std::size_t>(domainGrid.x) * static_cast<std::size_t>(domainGrid.y) *
                static_cast<std::size_t>(domainGrid.z) !=
            spatialDecompositionSettings.numberOfThreads)
    {
      throw std::runtime_error(
          std::format("[Input reader]: the product of 'DomainGrid' [{}, {}, {}] must equal 'NumberOfThreads' ({})\n",
                      domainGrid.x, domainGrid.y, domainGrid.z, spatialDecompositionSettings.numberOfThreads));
    }
    spatialDecompositionSettings.domainGrid = domainGrid;
  }

  // The per-system force-field settings come first: the components are built with the force field of their
  // system (its charge switch decides which intramolecular Coulomb pairs exist), so a per-system 'ForceField'
  // or 'ChargeMethod' has to be known before the 'Components' section is read.
  if (parsed_data.contains("Systems"))
  {
    phastGPUOverrides.assign(forceFields.size(), std::nullopt);
    for (std::size_t systemId = 0; auto& [key, value] : parsed_data["Systems"].items())
    {
      if (value.contains("ForceField") && value["ForceField"].is_string())
      {
        std::string name = value["ForceField"].get<std::string>();
        forceFields[systemId] = ForceField::readForceField(name, "force_field.json");
      }

      if (value.contains("OmitEwaldFourier") && value["OmitEwaldFourier"].is_boolean())
      {
        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }
        forceFields[systemId]->omitEwaldFourier = value["OmitEwaldFourier"].get<bool>();
      }

      if (value.contains("ComputePolarization") && value["ComputePolarization"].is_boolean())
      {
        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }
        forceFields[systemId]->computePolarization = value["ComputePolarization"].get<bool>();
      }
      if (value.contains("PHASTMutualPolarization"))
      {
        if (!forceFields[systemId] || !value["PHASTMutualPolarization"].is_boolean())
          throw std::runtime_error("[Input reader]: PHASTMutualPolarization requires a force field and a boolean");
        forceFields[systemId]->phastMutualPolarization = value["PHASTMutualPolarization"].get<bool>();
        if (forceFields[systemId]->phastMutualPolarization && forceFields[systemId]->computePolarization)
          throw std::runtime_error("[Input reader]: PHASTMutualPolarization and ComputePolarization are exclusive");
      }

      if (value.contains("OmitInterPolarization"))
      {
        if (!forceFields[systemId] || !value["OmitInterPolarization"].is_boolean())
          throw std::runtime_error("[Input reader]: OmitInterPolarization requires a force field and a boolean value");
        forceFields[systemId]->omitInterPolarization = value["OmitInterPolarization"].get<bool>();
      }
      const bool solverOptions = value.contains("PolarizationSolver") || value.contains("PolarizationDamping") ||
                                 value.contains("PolarizationTolerance") || value.contains("PolarizationMaximumIterations");
      if (value.contains("PolarizationModel") || solverOptions)
      {
        if (!forceFields[systemId]) throw std::runtime_error("PolarizationModel requires a force field");
        auto& ff = *forceFields[systemId];
        using P = ForceFieldSettings::Polarization;
        auto& p = ff.settings.polarization;
        for (const auto* option : {"PolarizationModel", "PolarizationSolver", "PolarizationDamping"})
          if (value.contains(option) && !value.at(option).is_string())
            throw std::runtime_error(std::format("{} must be a string", option));
        const auto model = value.value("PolarizationModel", std::string("Direct"));
        if (model != "Direct" && model != "Mutual")
          throw std::runtime_error("PolarizationModel must be Direct or Mutual");
        p.model = model == "Mutual" ? P::Model::Mutual : P::Model::Direct;
        if (solverOptions && !ff.mutualPolarization())
          throw std::runtime_error("Polarization solver and damping options require PolarizationModel Mutual");
        if (ff.mutualPolarization())
        {
          if (!value.contains("OmitInterPolarization")) ff.omitInterPolarization = false;
          if (!value.contains("UseEwaldGuestPolarization")) ff.useEwaldGuestPolarization = true;
          if (value.value("PolarizationSolver", std::string("PCG")) != "PCG")
            throw std::runtime_error("PolarizationSolver must be PCG");
          const auto damping = value.value("PolarizationDamping", std::string("Thole"));
          if (damping == "TholeFull") p.damping = P::Damping::TholeFull;
          else if (damping == "Thole") p.damping = P::Damping::Thole;
          else if (damping == "None") p.damping = P::Damping::None;
          else throw std::runtime_error("PolarizationDamping must be TholeFull, Thole or None");
          if (value.contains("PolarizationMaximumIterations") && !value["PolarizationMaximumIterations"].is_number_unsigned())
            throw std::runtime_error("PolarizationMaximumIterations must be a positive integer");
          p.maximumIterations = value.value("PolarizationMaximumIterations", p.maximumIterations);
          if (value.contains("PolarizationTolerance") && !value["PolarizationTolerance"].is_number())
            throw std::runtime_error("PolarizationTolerance must be a number in (0,1)");
          p.tolerance = value.value("PolarizationTolerance", p.tolerance);
        }
      }
      if (value.contains("UseEwaldGuestPolarization"))
      {
        if (!forceFields[systemId] || !value["UseEwaldGuestPolarization"].is_boolean())
          throw std::runtime_error("[Input reader]: UseEwaldGuestPolarization requires a force field and a boolean value");
        auto& ff = *forceFields[systemId];
        ff.useEwaldGuestPolarization = value["UseEwaldGuestPolarization"].get<bool>();
        if (ff.useEwaldGuestPolarization && !value.contains("OmitInterPolarization")) ff.omitInterPolarization = false;
      }
      if (value.contains("PHASTMBD") || value.contains("PHASTMBDDamping") || value.contains("PHASTGPU"))
      {
        if (!forceFields[systemId]) throw std::runtime_error("[Input reader]: PHAST needs a force field");
        auto& ff = *forceFields[systemId];
        for (const auto* key : {"PHASTMBD", "PHASTGPU"})
          if (value.contains(key) && !value[key].is_boolean())
            throw std::runtime_error(std::format("[Input reader]: {} requires a boolean", key));
        if (value.contains("PHASTMBD")) ff.phastMBD = value["PHASTMBD"].get<bool>();
        if (value.contains("PHASTGPU"))
        {
          ff.phastGPU = value["PHASTGPU"].get<bool>();
          if (systemId < phastGPUOverrides.size()) phastGPUOverrides[systemId] = ff.phastGPU;
        }
        if (value.contains("PHASTMBDDamping"))
        {
          if (!ff.phastMBD || !value["PHASTMBDDamping"].is_number())
            throw std::runtime_error("[Input reader]: PHASTMBDDamping needs PHASTMBD and a positive number in 1/A");
          ff.phastMBDDamping = value["PHASTMBDDamping"].get<double>();
          if (!isFiniteValue(ff.phastMBDDamping) || ff.phastMBDDamping <= 0.0)
            throw std::runtime_error("[Input reader]: PHASTMBDDamping must be finite and positive");
        }
        if (ff.phastGPU && !restartFromBinary && !(ff.phastMBD || ff.phastMutualPolarization))
          throw std::runtime_error("[Input reader]: PHASTGPU requires PHASTMBD or PHASTMutualPolarization");
        if (ff.phastGPU) Interactions::requirePHASTGPU();
      }

      if (value.contains("ChargeMethod") && value["ChargeMethod"].is_string())
      {
        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }

        std::string chargeMethodString = value["ChargeMethod"].get<std::string>();

        if (caseInSensStringCompare(chargeMethodString, "None"))
        {
          forceFields[systemId]->chargeMethod = ForceField::ChargeMethod::Ewald;
          forceFields[systemId]->useCharge = false;
        }
        else
        {
          forceFields[systemId]->chargeMethod = ForceField::chargeMethodFromString(chargeMethodString);
          forceFields[systemId]->useCharge = true;
        }
      }

      if (value.contains("ModifiedShiftedForceBeta") && value["ModifiedShiftedForceBeta"].is_number())
      {
        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }
        forceFields[systemId]->modifiedShiftedForceBeta = value["ModifiedShiftedForceBeta"].get<double>();
        if (forceFields[systemId]->modifiedShiftedForceBeta <= 0.0)
        {
          throw std::runtime_error("[Input reader]: ModifiedShiftedForceBeta must be positive\n");
        }
      }

      systemId++;
    }
  }

  // count number of components
  std::size_t jsonNumberOfComponents{};
  if (parsed_data.contains("Components"))
  {
    jsonNumberOfComponents = parsed_data["Components"].size();
  }

  // pre-allocate the vector of vector (jsonNumberOfSystems x jsonNumberOfComponents), i.e. for each system a list of
  // components
  std::vector<std::vector<Component>> jsonComponents(jsonNumberOfSystems,
                                                     std::vector<Component>(jsonNumberOfComponents));

  // for each system, the imposed chemical potential of each component (internal energy units, thermal wavelength
  // absorbed), if given
  std::vector<std::vector<std::optional<double>>> jsonChemicalPotentials(
      jsonNumberOfSystems, std::vector<std::optional<double>>(jsonNumberOfComponents));

  // for each system, a list of how many molecules to create for each component
  std::vector<std::vector<std::size_t>> jsonCreateNumberOfMolecules(jsonNumberOfSystems,
                                                                    std::vector<std::size_t>(jsonNumberOfComponents));

  std::vector<std::vector<std::vector<double3>>> jsonRestartFilePositions(
      jsonNumberOfSystems, std::vector<std::vector<double3>>(jsonNumberOfComponents, std::vector<double3>()));

  std::vector<std::vector<Reaction>> jsonReactions(jsonNumberOfSystems);

  // species names of components whose 'LnPartitionFunction' is computed from the embedded
  // thermochemical databases; resolved per system once 'ExternalTemperature' is known
  std::vector<std::optional<std::string>> jsonLnPartitionFunctionSpecies(jsonNumberOfComponents);

  // Parse component options
  if (parsed_data.contains("Components"))
  {
    std::set<std::string> usedComponentNames{};
    for (std::size_t componentId = 0; auto& [_, item] : parsed_data["Components"].items())
    {
      std::vector<MCMoveProbabilities> move_probabilities(jsonNumberOfSystems);

      if (!item.contains("Name") && !item.contains("FileName"))
      {
        throw std::runtime_error(std::format(
            "[Input reader]: component must have a key 'Name' and/or 'FileName' with a value of string-type\n"));
      }

      // 'FileName' locates the definition file (path allowed); 'Name' is the component identity. When only
      // 'FileName' is given the name is derived from the file stem; when only 'Name' is given the definition is
      // looked up as 'Name.json' in the working directory or RASPA_DIR.
      std::string jsonComponentFileName{};
      std::string jsonComponentName{};
      if (item.contains("FileName"))
      {
        if (!item["FileName"].is_string())
        {
          throw std::runtime_error(
              std::format("[Input reader]: component 'FileName' must have a value of string-type\n"));
        }
        jsonComponentFileName = item["FileName"].get<std::string>();
        jsonComponentName = deriveNameFromFileName("component", jsonComponentFileName);
      }
      if (item.contains("Name"))
      {
        jsonComponentName = item["Name"].get<std::string>();
        checkNameIsNotAPath("component", jsonComponentName);
        if (jsonComponentFileName.empty())
        {
          jsonComponentFileName = jsonComponentName;
        }
      }
      if (item.contains("MoleculeDefinition"))
      {
        if (!item["MoleculeDefinition"].is_string())
        {
          throw std::runtime_error(
              std::format("[Input reader]: component 'MoleculeDefinition' must have a value of string-type\n"));
        }
        jsonComponentFileName =
            resolveMoleculeFileName(jsonComponentFileName, item["MoleculeDefinition"].get<std::string>());
      }

      if (!usedComponentNames.insert(jsonComponentName).second)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: duplicate component name '{}'; component names must be unique because they key "
            "output files and restart data (use 'Name' to disambiguate components sharing a 'FileName')\n",
            jsonComponentName));
      }

      // A type that is neither of the two is an error. It was passed over, a value that is no string as well, and
      // the component was an adsorbate: a cation written as "Cations" was left out of the mass of the framework
      // that the loadings are per, and was a molecule to count, to exchange and to regrow like the adsorbates.
      Component::Type componentType = Component::Type::Adsorbate;
      if (item.contains("Type"))
      {
        if (!item["Type"].is_string())
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': 'Type' must be a string, \"Adsorbate\" or \"Cation\"\n",
              jsonComponentName));
        }
        std::string typeString = item["Type"].get<std::string>();
        if (caseInSensStringCompare(typeString, "Adsorbate"))
        {
          componentType = Component::Type::Adsorbate;
        }
        else if (caseInSensStringCompare(typeString, "Cation"))
        {
          componentType = Component::Type::Cation;
        }
        else
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': unknown 'Type' '{}'; it is \"Adsorbate\" or \"Cation\"\n",
              jsonComponentName, typeString));
        }
      }

      // Convenience notation listing the properties as a single value. These will then be taken for all systems.
      // ========================================================================================================
      //

      if (item.contains("TranslationProbability") && item["TranslationProbability"].is_number())
      {
        double translationProbability = item["TranslationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Translation, translationProbability);
        }
      }

      if (item.contains("RandomTranslationProbability") && item["RandomTranslationProbability"].is_number())
      {
        double randomTranslationProbability = item["RandomTranslationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::RandomTranslation, randomTranslationProbability);
        }
      }

      if (item.contains("TranslationSmartMCProbability") && item["TranslationSmartMCProbability"].is_number())
      {
        double translationSmartMCProbability = item["TranslationSmartMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::TranslationSmartMC, translationSmartMCProbability);
        }
      }
      // Backward-compatible alias for the renamed TranslationSmartMCProbability keyword.
      if (item.contains("ForceBiasTranslationProbability") && item["ForceBiasTranslationProbability"].is_number())
      {
        double translationSmartMCProbability = item["ForceBiasTranslationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::TranslationSmartMC, translationSmartMCProbability);
        }
      }

      if (item.contains("RotationSmartMCProbability") && item["RotationSmartMCProbability"].is_number())
      {
        double rotationSmartMCProbability = item["RotationSmartMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::RotationSmartMC, rotationSmartMCProbability);
        }
      }

      if (item.contains("TranslationRotationSmartMCProbability") &&
          item["TranslationRotationSmartMCProbability"].is_number())
      {
        double translationRotationSmartMCProbability = item["TranslationRotationSmartMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::TranslationRotationSmartMC,
                                               translationRotationSmartMCProbability);
        }
      }

      if (item.contains("RotationProbability") && item["RotationProbability"].is_number())
      {
        double rotationProbability = item["RotationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Rotation, rotationProbability);
        }
      }

      if (item.contains("PivotProbability") && item["PivotProbability"].is_number())
      {
        double pivotProbability = item["PivotProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Pivot, pivotProbability);
        }
      }

      if (item.contains("PivotCBMCProbability") && item["PivotCBMCProbability"].is_number())
      {
        double pivotCBMCProbability = item["PivotCBMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PivotCBMC, pivotCBMCProbability);
        }
      }

      if (item.contains("CrankshaftProbability") && item["CrankshaftProbability"].is_number())
      {
        double crankshaftProbability = item["CrankshaftProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Crankshaft, crankshaftProbability);
        }
      }

      if (item.contains("ReptationProbability") && item["ReptationProbability"].is_number())
      {
        double reptationProbability = item["ReptationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Reptation, reptationProbability);
        }
      }

      for (const char *key : {"ConcertedRotationProbability", "ConRotProbability"})
      {
        if (item.contains(key) && item[key].is_number())
        {
          double concertedRotationProbability = item[key].get<double>();
          for (std::size_t i = 0; i < move_probabilities.size(); ++i)
          {
            move_probabilities[i].setProbability(Move::Types::ConcertedRotation, concertedRotationProbability);
          }
        }
      }

      if (item.contains("BeadDisplacementProbability") && item["BeadDisplacementProbability"].is_number())
      {
        double beadDisplacementProbability = item["BeadDisplacementProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::BeadDisplacement, beadDisplacementProbability);
        }
      }

      if (item.contains("BeadFlipProbability") && item["BeadFlipProbability"].is_number())
      {
        double beadFlipProbability = item["BeadFlipProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::BeadFlip, beadFlipProbability);
        }
      }

      if (item.contains("DoubleBridgingProbability") && item["DoubleBridgingProbability"].is_number())
      {
        double doubleBridgingProbability = item["DoubleBridgingProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::DoubleBridging, doubleBridgingProbability);
        }
      }

      for (const char *key : {"IntramolecularDoubleRebridgingProbability", "DoubleRebridgingProbability"})
      {
        if (item.contains(key) && item[key].is_number())
        {
          double doubleRebridgingProbability = item[key].get<double>();
          for (std::size_t i = 0; i < move_probabilities.size(); ++i)
          {
            move_probabilities[i].setProbability(Move::Types::IntramolecularDoubleRebridging,
                                                 doubleRebridgingProbability);
          }
        }
      }

      if (item.contains("RandomRotationProbability") && item["RandomRotationProbability"].is_number())
      {
        double randomRotationProbability = item["RandomRotationProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::RandomRotation, randomRotationProbability);
        }
      }

      if (item.contains("ReinsertionProbability") && item["ReinsertionProbability"].is_number())
      {
        double reinsertionCBMCProbability = item["ReinsertionProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::ReinsertionCBMC, reinsertionCBMCProbability);
        }
      }

      if (item.contains("PartialReinsertionProbability") && item["PartialReinsertionProbability"].is_number())
      {
        double partial_reinsertion_CBMC_probability = item["PartialReinsertionProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PartialReinsertionCBMC,
                                               partial_reinsertion_CBMC_probability);
        }
      }

      if (item.contains("IdentityChangeProbability") && item["IdentityChangeProbability"].is_number())
      {
        double identity_change_CBMC_probability = item["IdentityChangeProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::IdentityChangeCBMC, identity_change_CBMC_probability);
        }
      }

      if (item.contains("IdentitySwitchProbability") && item["IdentitySwitchProbability"].is_number())
      {
        double identity_switch_CBMC_probability = item["IdentitySwitchProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::IdentitySwitchCBMC, identity_switch_CBMC_probability);
        }
      }

      if (item.contains("SwapConventionalProbability") && item["SwapConventionalProbability"].is_number())
      {
        double swapProbability = item["SwapConventionalProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Swap, swapProbability);
        }
      }

      if (item.contains("SwapProbability") && item["SwapProbability"].is_number())
      {
        double swapCBMCProbability = item["SwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::SwapCBMC, swapCBMCProbability);
        }
      }

      if (item.contains("SwapMultiTrialProbability") && item["SwapMultiTrialProbability"].is_number())
      {
        double probability = item["SwapMultiTrialProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::SwapMultiTrialCBMC, probability);
        }
      }

      if (item.contains("FractionalIdentityExchangeProbability"))
      {
        const auto& value = item["FractionalIdentityExchangeProbability"];
        if (!value.is_number() || !isFiniteValue(value.get<double>()) || value.get<double>() < 0.0)
          throw std::runtime_error("[Input reader]: FractionalIdentityExchangeProbability must be a nonnegative weight");
        if (value.get<double>() > 0.0 && tmmcFractionalIdentityExchangeFraction > 0.0)
          throw std::runtime_error("[Input reader]: choose either FractionalIdentityExchangeProbability or "
                                   "TMMCFractionalIdentityExchangeFraction");
        for (auto& probabilities : move_probabilities)
          probabilities.setProbability(Move::Types::FractionalIdentityExchange, value.get<double>());
      }
      if (item.contains("FractionalReinsertionProbability") && item["FractionalReinsertionProbability"].is_number())
      {
        double probability = item["FractionalReinsertionProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::FractionalReinsertionCBMC, probability);
        }
      }

      if (item.contains("ReinsertionMultiTrialProbability") && item["ReinsertionMultiTrialProbability"].is_number())
      {
        double probability = item["ReinsertionMultiTrialProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::ReinsertionMultiTrialCBMC, probability);
        }
      }

      if (item.contains("PairSwapConventionalProbability") && item["PairSwapConventionalProbability"].is_number())
      {
        double pairSwapProbability = item["PairSwapConventionalProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PairSwap, pairSwapProbability);
        }
      }

      if (item.contains("PairSwapProbability") && item["PairSwapProbability"].is_number())
      {
        double pairSwapCBMCProbability = item["PairSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PairSwapCBMC, pairSwapCBMCProbability);
        }
      }

      if (item.contains("GroupSwapConventionalProbability") && item["GroupSwapConventionalProbability"].is_number())
      {
        double groupSwapProbability = item["GroupSwapConventionalProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GroupSwap, groupSwapProbability);
        }
      }

      if (item.contains("GroupSwapProbability") && item["GroupSwapProbability"].is_number())
      {
        double groupSwapCBMCProbability = item["GroupSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GroupSwapCBMC, groupSwapCBMCProbability);
        }
      }

      if (item.contains("CFCMC_GroupSwapProbability") && item["CFCMC_GroupSwapProbability"].is_number())
      {
        double groupSwapCFCMCProbability = item["CFCMC_GroupSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GroupSwapCFCMC, groupSwapCFCMCProbability);
        }
      }

      if (item.contains("CFCMC_CBMC_GroupSwapProbability") && item["CFCMC_CBMC_GroupSwapProbability"].is_number())
      {
        double groupSwapCBCFCMCProbability = item["CFCMC_CBMC_GroupSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GroupSwapCBCFCMC, groupSwapCBCFCMCProbability);
        }
      }

      if (item.contains("TetheredProtonHopProbability") && item["TetheredProtonHopProbability"].is_number())
      {
        double tetheredProtonHopProbability = item["TetheredProtonHopProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::TetheredProtonHop, tetheredProtonHopProbability);
        }
      }

      if (item.contains("CFCMC_PairSwapProbability") && item["CFCMC_PairSwapProbability"].is_number())
      {
        double pairSwapCFCMCProbability = item["CFCMC_PairSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PairSwapCFCMC, pairSwapCFCMCProbability);
        }
      }

      if (item.contains("CFCMC_CBMC_PairSwapProbability") && item["CFCMC_CBMC_PairSwapProbability"].is_number())
      {
        double pairSwapCBCFCMCProbability = item["CFCMC_CBMC_PairSwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::PairSwapCBCFCMC, pairSwapCBCFCMCProbability);
        }
      }

      if (item.contains("CFCMC_SwapProbability") && item["CFCMC_SwapProbability"].is_number())
      {
        double swapCFCMCProbability = item["CFCMC_SwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::SwapCFCMC, swapCFCMCProbability);
        }
      }

      if (item.contains("CFCMC_CBMC_SwapProbability") && item["CFCMC_CBMC_SwapProbability"].is_number())
      {
        double swapCBCFCMCProbability = item["CFCMC_CBMC_SwapProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::SwapCBCFCMC, swapCBCFCMCProbability);
        }
      }

      if (item.contains("GibbsSwapCFCMCProbability") && item["GibbsSwapCFCMCProbability"].is_number())
      {
        double gibbsSwapCFCMCProbability = item["GibbsSwapCFCMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsSwapCFCMC, gibbsSwapCFCMCProbability);
        }
      }

      if (item.contains("GibbsSwapCBCFCMCProbability") && item["GibbsSwapCBCFCMCProbability"].is_number())
      {
        double gibbsSwapCBCFCMCProbability = item["GibbsSwapCBCFCMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsSwapCBCFCMC, gibbsSwapCBCFCMCProbability);
        }
      }

      if (item.contains("GibbsConventionalCBCFCMCProbability") &&
          item["GibbsConventionalCBCFCMCProbability"].is_number())
      {
        double gibbsConventionalCBCFCMCProbability = item["GibbsConventionalCBCFCMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsConventionalCBCFCMC,
                                               gibbsConventionalCBCFCMCProbability);
        }
      }

      if (item.contains("GibbsConventionalCFCMCProbability") && item["GibbsConventionalCFCMCProbability"].is_number())
      {
        double gibbsConventionalCFCMCProbability = item["GibbsConventionalCFCMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsConventionalCFCMC, gibbsConventionalCFCMCProbability);
        }
      }

      if (item.contains("GibbsSwapCBMCProbability") && item["GibbsSwapCBMCProbability"].is_number())
      {
        double gibbsSwapCBMCProbability = item["GibbsSwapCBMCProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsSwapCBMC, gibbsSwapCBMCProbability);
        }
      }

      if (item.contains("GibbsSwapMultiTrialProbability") && item["GibbsSwapMultiTrialProbability"].is_number())
      {
        double probability = item["GibbsSwapMultiTrialProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsSwapMultiTrialCBMC, probability);
        }
      }

      if (item.contains("GibbsIdentityChangeProbability") && item["GibbsIdentityChangeProbability"].is_number())
      {
        double gibbsIdentityChangeCBMCProbability = item["GibbsIdentityChangeProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::GibbsIdentityChangeCBMC,
                                               gibbsIdentityChangeCBMCProbability);
        }
      }

      if (item.contains("WidomProbability") && item["WidomProbability"].is_number())
      {
        double widomProbability = item["WidomProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::Widom, widomProbability);
        }
      }

      if (item.contains("CFCMC_WidomProbability") && item["CFCMC_WidomProbability"].is_number())
      {
        double widomCFCMCProbability = item["CFCMC_WidomProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::WidomCFCMC, widomCFCMCProbability);
        }
      }

      if (item.contains("CFCMC_CBMC_WidomProbability") && item["CFCMC_CBMC_WidomProbability"].is_number())
      {
        double widomCBCFCMCProbability = item["CFCMC_CBMC_WidomProbability"].get<double>();
        for (std::size_t i = 0; i < move_probabilities.size(); ++i)
        {
          move_probabilities[i].setProbability(Move::Types::WidomCBCFCMC, widomCBCFCMCProbability);
        }
      }

      if (item.contains("CreateNumberOfMolecules") && item["CreateNumberOfMolecules"].is_number_integer())
      {
        std::size_t n = nonNegativeInteger(item, "CreateNumberOfMolecules");
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonCreateNumberOfMolecules[i][componentId] = n;
        }
      }

      // construct Component
      for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
      {
        if (!forceFields[i].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }

        jsonComponents[i][componentId] =
            Component(componentType, componentId, forceFields[i].value(), jsonComponentName, jsonComponentFileName,
                      jsonNumberOfBlocks, jsonNumberOfLambdaBins, move_probabilities[i]);
        // The probe sites are known only after reading the molecule file. Resolve
        // the grid before loading any bias files or creating fractional molecules.
        if (autoLambdaBins && (move_probabilities[i].getProbability(Move::Types::SwapCFCMC) > 0.0 ||
                               move_probabilities[i].getProbability(Move::Types::SwapCBCFCMC) > 0.0))
        {
          auto& probe = jsonComponents[i][componentId];
          const auto sites = probe.atoms.size();
          const auto& ff = *forceFields[i];
          const bool electrostatic = !vdwOnlyProbe(ff, probe);
          // Leave enough VDW intervals for the dense windows that form after early grid tuning.
          const auto bins = probe.rigid && sites == 1uz && !electrostatic && tmmcOptimizeLambda ? 8uz
                            : probe.rigid && sites <= 3uz ? 10uz
                            : std::clamp(sites + 6uz + 2uz * (electrostatic + !probe.rigid), 12uz, 20uz);
          numberOfLambdaBins = jsonNumberOfLambdaBins = bins;
          for (auto* grid : {&probe.lambdaGC, &probe.lambdaGibbs, &probe.lambdaPairSwap, &probe.lambdaPairSwapCB,
                             &probe.lambdaGroupSwap, &probe.lambdaGroupSwapCB})
            *grid = PropertyLambdaProbabilityHistogram(jsonNumberOfBlocks, bins);
        }
      }

      // The choice of a component for the energy-biased insertion, which overrides that of its system. It was put
      // in the component before the component was constructed, above: the construction then replaced it with a
      // component that has no choice of its own, so that "UseEnergyBias" of a component was read, checked and never
      // used, every component following its system. (The name in the message was that of the same component before
      // its construction, an empty one.)
      if (item.contains("UseEnergyBias"))
      {
        if (!item["UseEnergyBias"].is_boolean())
        {
          throw std::runtime_error(std::format("[Input reader]: 'UseEnergyBias' of component '{}' must be a boolean\n",
                                               jsonComponentName));
        }
        const bool compEnergyBias = item["UseEnergyBias"].get<bool>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].useEnergyBias = compEnergyBias;
        }
      }

      if (item.contains("StartingBead") && item["StartingBead"].is_number_integer())
      {
        std::size_t n = nonNegativeInteger(item, "StartingBead");
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          // reroots the growth graph of the component at the new bead
          jsonComponents[i][componentId].setStartingBead(n);
        }
      }

      // (after the construction of the component, which would reset it)
      if (item.contains("NumberOfTrialMolecules") && item["NumberOfTrialMolecules"].is_number_integer())
      {
        std::int64_t numberOfTrialMolecules = item["NumberOfTrialMolecules"].get<std::int64_t>();
        if (numberOfTrialMolecules < 1)
        {
          throw std::runtime_error(std::format("[Input reader]: NumberOfTrialMolecules must be at least 1\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].numberOfTrialMolecules = static_cast<std::size_t>(numberOfTrialMolecules);
        }
      }

      if (item.contains("PivotRandomizationFraction") && item["PivotRandomizationFraction"].is_number())
      {
        double pivotRandomizationFraction = item["PivotRandomizationFraction"].get<double>();
        if (pivotRandomizationFraction < 0.0 || pivotRandomizationFraction > 1.0)
        {
          throw std::runtime_error(std::format("[Input reader]: PivotRandomizationFraction must be in [0, 1]\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].pivotRandomizationFraction = pivotRandomizationFraction;
        }
      }

      if (item.contains("PivotCBMCNumberOfTrialAngles") && item["PivotCBMCNumberOfTrialAngles"].is_number_integer())
      {
        std::int64_t numberOfTrialAngles = item["PivotCBMCNumberOfTrialAngles"].get<std::int64_t>();
        if (numberOfTrialAngles < 1)
        {
          throw std::runtime_error(std::format("[Input reader]: PivotCBMCNumberOfTrialAngles must be at least 1\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].pivotCBMCNumberOfTrialAngles = static_cast<std::size_t>(numberOfTrialAngles);
        }
      }

      if (item.contains("PivotCBMCRandomizationFraction") && item["PivotCBMCRandomizationFraction"].is_number())
      {
        double fraction = item["PivotCBMCRandomizationFraction"].get<double>();
        if (fraction < 0.0 || fraction > 1.0)
        {
          throw std::runtime_error(std::format("[Input reader]: PivotCBMCRandomizationFraction must be in [0, 1]\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].pivotCBMCRandomizationFraction = fraction;
        }
      }

      if (item.contains("CrankshaftRandomizationFraction") && item["CrankshaftRandomizationFraction"].is_number())
      {
        double crankshaftRandomizationFraction = item["CrankshaftRandomizationFraction"].get<double>();
        if (crankshaftRandomizationFraction < 0.0 || crankshaftRandomizationFraction > 1.0)
        {
          throw std::runtime_error(std::format("[Input reader]: CrankshaftRandomizationFraction must be in [0, 1]\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].crankshaftRandomizationFraction = crankshaftRandomizationFraction;
        }
      }

      if (item.contains("ConcertedRotationRandomizationFraction") &&
          item["ConcertedRotationRandomizationFraction"].is_number())
      {
        double fraction = item["ConcertedRotationRandomizationFraction"].get<double>();
        if (fraction < 0.0 || fraction > 1.0)
        {
          throw std::runtime_error(
              std::format("[Input reader]: ConcertedRotationRandomizationFraction must be in [0, 1]\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].concertedRotationRandomizationFraction = fraction;
        }
      }

      if (item.contains("BeadFlipRandomizationFraction") && item["BeadFlipRandomizationFraction"].is_number())
      {
        double fraction = item["BeadFlipRandomizationFraction"].get<double>();
        if (fraction < 0.0 || fraction > 1.0)
        {
          throw std::runtime_error(std::format("[Input reader]: BeadFlipRandomizationFraction must be in [0, 1]\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].beadFlipRandomizationFraction = fraction;
        }
      }

      if (item.contains("CrankshaftMaxSegmentSize") && item["CrankshaftMaxSegmentSize"].is_number_integer())
      {
        std::size_t crankshaftMaxSegmentSize = nonNegativeInteger(item, "CrankshaftMaxSegmentSize");
        if (crankshaftMaxSegmentSize == 0)
        {
          throw std::runtime_error(std::format("[Input reader]: CrankshaftMaxSegmentSize must be at least 1\n"));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].crankshaftMaxSegmentSize = crankshaftMaxSegmentSize;
        }
      }

      if (item.contains("FugacityCoefficient") && item["FugacityCoefficient"].is_number())
      {
        // 0 asks for the Peng-Robinson fugacity coefficient, as an omitted value does
        double fugacity_coefficient = item["FugacityCoefficient"].get<double>();
        // A negative coefficient, or one that is not finite, used to go into the fugacity of the reservoir as it
        // was: a negative fugacity makes every insertion probability negative and the run goes on without one.
        if (!isFiniteValue(fugacity_coefficient) || !(fugacity_coefficient >= 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': 'FugacityCoefficient' must be positive and finite (0 or left out "
              "for the equation of state), got {}\n",
              jsonComponentName, fugacity_coefficient));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          if (fugacity_coefficient == 0.0) continue;
          jsonComponents[i][componentId].fugacityCoefficient = fugacity_coefficient;
          jsonComponents[i][componentId].fugacityCoefficientGiven = true;
        }
      }

      if (item.contains("IdealGasRosenbluthWeight") && item["IdealGasRosenbluthWeight"].is_number())
      {
        double ideal_gas_rosenbluth_weight = item["IdealGasRosenbluthWeight"].get<double>();
        // The weight divides the Rosenbluth weight of every insertion and deletion: zero, a negative value or
        // one that is not finite gave acceptance rules that divide by zero or have the wrong sign, and was taken
        // as it came.
        if (!isFiniteValue(ideal_gas_rosenbluth_weight) || !(ideal_gas_rosenbluth_weight > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': 'IdealGasRosenbluthWeight' must be positive and finite, got {}\n",
              jsonComponentName, ideal_gas_rosenbluth_weight));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].idealGasRosenbluthWeight = ideal_gas_rosenbluth_weight;
        }
      }

      // how far a weight that is not given is computed: the standard error of its mean over the mean
      if (item.contains("IdealGasRosenbluthWeightTolerance"))
      {
        if (!item["IdealGasRosenbluthWeightTolerance"].is_number() ||
            !(item["IdealGasRosenbluthWeightTolerance"].get<double>() > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'IdealGasRosenbluthWeightTolerance' of component '{}' must be a positive number "
              "(the relative standard error, e.g. 0.005)\n",
              jsonComponents[0][componentId].name));
        }
        const double tolerance = item["IdealGasRosenbluthWeightTolerance"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].idealGasRosenbluthWeightTolerance = tolerance;
        }
      }

      // SHAKE/RATTLE of the FIXED bonds in molecular dynamics: the relative tolerance of the constrained lengths
      // and the iteration limit per molecule and step
      if (item.contains("ConstraintTolerance"))
      {
        if (!item["ConstraintTolerance"].is_number() || !(item["ConstraintTolerance"].get<double>() > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'ConstraintTolerance' of component '{}' must be a positive number (the relative "
              "error of a constrained bond length, e.g. 1e-8)\n",
              jsonComponents[0][componentId].name));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].constraintTolerance = item["ConstraintTolerance"].get<double>();
        }
      }
      if (item.contains("ConstraintMaximumIterations"))
      {
        if (!item["ConstraintMaximumIterations"].is_number_unsigned() ||
            item["ConstraintMaximumIterations"].get<std::size_t>() == 0)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'ConstraintMaximumIterations' of component '{}' must be a positive integer\n",
              jsonComponents[0][componentId].name));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].constraintMaximumIterations =
              item["ConstraintMaximumIterations"].get<std::size_t>();
        }
      }

      // The mean intramolecular energy of the molecule in the ideal gas [K]: the reference the enthalpy of
      // adsorption (and the isosteric heat of the reweighting drivers) of a flexible molecule is measured from.
      // The component carried it and every such output subtracted it, but no key set it.
      if (item.contains("IdealGasEnergy") && item["IdealGasEnergy"].is_number())
      {
        const double ideal_gas_energy = item["IdealGasEnergy"].get<double>() * Units::KelvinToEnergy;
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].idealGasEnergy = ideal_gas_energy;
        }
      }

      if (item.contains("CrossSection") && item["CrossSection"].is_number())
      {
        const double cross_section = item["CrossSection"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].crossSection = cross_section;
        }
      }

      if (item.contains("LiquidVolume") && item["LiquidVolume"].is_number())
      {
        const double liquid_volume = item["LiquidVolume"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].liquidVolume = liquid_volume;
        }
      }

      if (item.contains("SaturationPressure") && item["SaturationPressure"].is_number())
      {
        const double saturation_pressure = item["SaturationPressure"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].saturationPressure = saturation_pressure;
        }
      }

      if (item.contains("ChemicalPotential") && item["ChemicalPotential"].is_number())
      {
        const double chemicalPotential = item["ChemicalPotential"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonChemicalPotentials[i][componentId] = chemicalPotential;
        }
      }

      if (item.contains("MolFraction") && item["MolFraction"].is_number())
      {
        double mol_fraction = item["MolFraction"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].molFraction = mol_fraction;
        }
      }

      // a list of zero-based indices into 'Components': a negative number wrapped around to a huge index and an
      // index past the components was skipped without a word (a group that lost a member, a one-based list)
      const auto componentIndices = [&](const auto& object, const char* key)
      {
        std::vector<std::size_t> indices{};
        for (const auto& entry : object[key])
        {
          if (!entry.is_number_unsigned() || entry.template get<std::size_t>() >= jsonNumberOfComponents)
          {
            throw std::runtime_error(std::format(
                "[Input reader]: '{}' of component '{}' must list indices of components ({} components; the "
                "indices are zero-based), got {}\n",
                key, jsonComponentName, jsonNumberOfComponents, entry.dump()));
          }
          indices.push_back(entry.template get<std::size_t>());
        }
        return indices;
      };

      if (item.contains("PairComponent") && item["PairComponent"].is_number_integer())
      {
        std::size_t pair_component = nonNegativeInteger(item, "PairComponent");
        // a zero-based index into 'Components': out of range, the pair moves read past the components
        if (pair_component >= jsonNumberOfComponents)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: 'PairComponent' {} is out of range ({} components; the index is zero-based)\n",
              pair_component, jsonNumberOfComponents));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].pairComponentId = pair_component;
        }
      }

      if (item.contains("MaximumPairDistance") && item["MaximumPairDistance"].is_number())
      {
        double maximum_pair_distance = item["MaximumPairDistance"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].maximumPairDistance = maximum_pair_distance;
        }
      }

      if (item.contains("GroupComponents") && item["GroupComponents"].is_array())
      {
        std::vector<std::size_t> group_component_ids =
            componentIndices(item, "GroupComponents");
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].groupComponentIds = group_component_ids;
        }
      }

      if (item.contains("MaximumGroupDistance") && item["MaximumGroupDistance"].is_number())
      {
        double maximum_group_distance = item["MaximumGroupDistance"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].maximumGroupDistance = maximum_group_distance;
        }
      }

      // Discrete candidate positions for the tethered proton-hop move: an array of groups, each
      // group an array of [x, y, z] fractional coordinates (in the simulation box) of the sites that
      // one proton can occupy (e.g. the oxygens around one framework Al).
      if (item.contains("TetheredProtonHopSites") && item["TetheredProtonHopSites"].is_array())
      {
        std::vector<std::vector<double3>> tethered_proton_hop_site_groups;
        for (auto& group_item : item["TetheredProtonHopSites"])
        {
          if (!group_item.is_array())
          {
            throw std::runtime_error(
                std::format("[Input reader]: component '{}' 'TetheredProtonHopSites' must be an array of groups, each "
                            "group an array of [x, y, z] fractional coordinates\n",
                            jsonComponentName));
          }

          std::vector<double3> group_sites;
          for (auto& site_item : group_item)
          {
            std::vector<double> coordinates =
                site_item.is_array() ? site_item.get<std::vector<double>>() : std::vector<double>{};
            if (coordinates.size() != 3)
            {
              throw std::runtime_error(
                  std::format("[Input reader]: component '{}' each 'TetheredProtonHopSites' entry must list exactly "
                              "three fractional coordinates [x, y, z]\n",
                              jsonComponentName));
            }
            group_sites.push_back(double3(coordinates[0], coordinates[1], coordinates[2]));
          }
          tethered_proton_hop_site_groups.push_back(std::move(group_sites));
        }

        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].tetheredProtonHopSiteGroups = tethered_proton_hop_site_groups;
        }
      }

      if (item.contains("IdentityChanges") && item["IdentityChanges"].is_array())
      {
        std::vector<std::size_t> identity_changes = componentIndices(item, "IdentityChanges");
        if (std::ranges::contains(identity_changes, componentId))
        {
          throw std::runtime_error(
              std::format("[Input reader]: component '{}' (id {}) cannot list itself in 'IdentityChanges'\n",
                          jsonComponentName, componentId));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].identityChanges = identity_changes;
        }
      }

      if (item.contains("IdentitySwitches") && item["IdentitySwitches"].is_array())
      {
        std::vector<std::size_t> identity_switches = componentIndices(item, "IdentitySwitches");
        if (std::ranges::contains(identity_switches, componentId))
        {
          throw std::runtime_error(
              std::format("[Input reader]: component '{}' (id {}) cannot list itself in 'IdentitySwitches'\n",
                          jsonComponentName, componentId));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].identitySwitches = identity_switches;
        }
      }

      if (item.contains("GibbsIdentityChanges") && item["GibbsIdentityChanges"].is_array())
      {
        std::vector<std::size_t> gibbs_identity_changes = componentIndices(item, "GibbsIdentityChanges");
        if (std::ranges::contains(gibbs_identity_changes, componentId))
        {
          throw std::runtime_error(
              std::format("[Input reader]: component '{}' (id {}) cannot list itself in 'GibbsIdentityChanges'\n",
                          jsonComponentName, componentId));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].gibbsIdentityChanges = gibbs_identity_changes;
        }
      }

      if (item.contains("ThermodynamicIntegration") && item["ThermodynamicIntegration"].is_boolean() &&
          simulationType != SimulationType::ParallelThermodynamicIntegration)
      {
        bool thermodynamic_integration = item["ThermodynamicIntegration"].get<bool>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].lambdaGC.computeDUdlambda = thermodynamic_integration;
        }
      }

      // selects which lambda the dU/dlambda group-tagging (thermodynamic integration) applies to:
      // "CFCMC" (default lambdaGC, also used by CB/CFCMC swap), "CFCMC_PairSwap", "CFCMC_CBMC_PairSwap",
      // "CFCMC_GroupSwap", or "CFCMC_CBMC_GroupSwap"
      if (item.contains("ThermodynamicIntegration") && item["ThermodynamicIntegration"].is_string())
      {
        std::string thermodynamicIntegrationString = item["ThermodynamicIntegration"].get<std::string>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          if (caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC") ||
              caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_Swap") ||
              caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_CBMC_Swap"))
          {
            jsonComponents[i][componentId].lambdaGC.computeDUdlambda = true;
          }
          else if (caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_PairSwap"))
          {
            jsonComponents[i][componentId].lambdaPairSwap.computeDUdlambda = true;
          }
          else if (caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_CBMC_PairSwap"))
          {
            jsonComponents[i][componentId].lambdaPairSwapCB.computeDUdlambda = true;
          }
          else if (caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_GroupSwap"))
          {
            jsonComponents[i][componentId].lambdaGroupSwap.computeDUdlambda = true;
          }
          else if (caseInSensStringCompare(thermodynamicIntegrationString, "CFCMC_CBMC_GroupSwap"))
          {
            jsonComponents[i][componentId].lambdaGroupSwapCB.computeDUdlambda = true;
          }
          else
          {
            throw std::runtime_error(
                std::format("Error [Component {}]: unknown 'ThermodynamicIntegration' value '{}' "
                            "(allowed: 'CFCMC', 'CFCMC_PairSwap', 'CFCMC_CBMC_PairSwap', 'CFCMC_GroupSwap', "
                            "'CFCMC_CBMC_GroupSwap')\n",
                            componentId, thermodynamicIntegrationString));
          }
        }
      }

      // Fixed lambda-bin for thermodynamic integration at constant lambda: fractional molecule(s)
      // are created and pinned at lambda = LambdaBinIndex / (NumberOfLambdaBins - 1); during
      // production <dU/dlambda> is accumulated in that single bin (one point of the
      // <dU/dlambda>(lambda) curve). The lambda coordinate is inferred from the component
      // definition: 'GroupComponents' pins the group-swap lambda, 'PairComponent' the ion-pair
      // lambda, otherwise the grand-canonical lambda.
      //
      // For "SimulationType": "ParallelThermodynamicIntegration" the bin index is assigned per
      // replica by the driver (replica k gets bin k); the TI component is marked either with
      // 'LambdaBinIndex' (value ignored) or with '"ThermodynamicIntegration": true'.
      std::optional<std::size_t> fixed_lambda_bin{std::nullopt};
      if (item.contains("LambdaBinIndex") && item["LambdaBinIndex"].is_number_integer())
      {
        fixed_lambda_bin = nonNegativeInteger(item, "LambdaBinIndex");
      }
      else if (simulationType == SimulationType::ParallelThermodynamicIntegration &&
               item.contains("ThermodynamicIntegration") && item["ThermodynamicIntegration"].is_boolean() &&
               item["ThermodynamicIntegration"].get<bool>())
      {
        fixed_lambda_bin = 0;
      }
      if (simulationType == SimulationType::ParallelThermodynamicIntegration && fixed_lambda_bin.has_value())
      {
        fixed_lambda_bin = 0;  // placeholder; the driver assigns bin k to replica k
      }

      if (fixed_lambda_bin.has_value())
      {
        std::size_t lambda_bin_index = fixed_lambda_bin.value();
        if (lambda_bin_index >= jsonNumberOfLambdaBins)
        {
          throw std::runtime_error(
              std::format("[Input reader]: component '{}': 'LambdaBinIndex' ({}) out of range, must be smaller than "
                          "'NumberOfLambdaBins' ({})\n",
                          jsonComponentName, lambda_bin_index, jsonNumberOfLambdaBins));
        }

        // fixed-lambda thermodynamic integration is incompatible with lambda-changing CFCMC moves
        const std::array<Move::Types, 12> lambdaChangingMoves{Move::Types::SwapCFCMC,
                                                              Move::Types::SwapCBCFCMC,
                                                              Move::Types::WidomCFCMC,
                                                              Move::Types::WidomCBCFCMC,
                                                              Move::Types::GibbsSwapCFCMC,
                                                              Move::Types::GibbsSwapCBCFCMC,
                                                              Move::Types::GibbsConventionalCFCMC,
                                                              Move::Types::GibbsConventionalCBCFCMC,
                                                              Move::Types::PairSwapCFCMC,
                                                              Move::Types::PairSwapCBCFCMC,
                                                              Move::Types::GroupSwapCFCMC,
                                                              Move::Types::GroupSwapCBCFCMC};
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          for (const Move::Types move : lambdaChangingMoves)
          {
            if (move_probabilities[i].getProbability(move) > 0.0)
            {
              throw std::runtime_error(
                  std::format("[Input reader]: component '{}': 'LambdaBinIndex' (fixed-lambda thermodynamic "
                              "integration) cannot be combined with lambda-changing CFCMC moves\n",
                              jsonComponentName));
            }
          }

          Component& component = jsonComponents[i][componentId];
          component.fixedLambdaBin = lambda_bin_index;

          if (!component.groupComponentIds.empty())
          {
            component.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::GroupSwap;
            component.lambdaGroupSwap.computeDUdlambda = true;
          }
          else if (component.pairComponentId.has_value())
          {
            if (component.pairComponentId.value() <= componentId)
            {
              throw std::runtime_error(
                  std::format("[Input reader]: component '{}': 'LambdaBinIndex' with 'PairComponent' must be set "
                              "on the first (lowest-index) component of the ion-pair\n",
                              jsonComponentName));
            }
            component.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::PairSwap;
            component.lambdaPairSwap.computeDUdlambda = true;
          }
          else
          {
            component.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::GC;
            component.lambdaGC.computeDUdlambda = true;
          }
        }
      }

      if (item.contains("BlockingPockets"))
      {
        BlockingPockets::Specification specification = BlockingPockets::parse(item["BlockingPockets"]);
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          Component& component = jsonComponents[i][componentId];
          component.blockingPockets.insert(component.blockingPockets.end(), specification.pockets.begin(),
                                           specification.pockets.end());
          component.automaticBlockingPockets = component.automaticBlockingPockets || specification.automatic;
        }
      }

      // Intra-molecular analyses of this component. These are component options: the molecule-properties
      // histograms, the gyration-tensor shape descriptors, the backbone chain statistics and the end-to-end
      // autocorrelation function each have a 'Compute...' switch with its own sampling schedule and sizing. The
      // settings are stored on the component (identical for every system); the System creates the accumulators
      // from them in 'initializeMoleculeProperties'.
      // ========================================================================================================

      auto readUnsigned = [&](const char* key, std::size_t& target)
      {
        if (item.contains(key) && item[key].is_number_unsigned())
        {
          target = item[key].get<std::size_t>();
        }
      };
      auto readNumber = [&](const char* key, double& target)
      {
        if (item.contains(key) && item[key].is_number())
        {
          target = item[key].get<double>();
        }
      };
      auto readOptionalNumber = [&](const char* key, std::optional<double>& target)
      {
        if (item.contains(key) && item[key].is_number())
        {
          target = item[key].get<double>();
        }
      };
      auto readWriteEvery = [&](const char* key, std::optional<std::size_t>& target)
      {
        if (item.contains(key) && item[key].is_number_unsigned())
        {
          std::size_t every = item[key].get<std::size_t>();
          target = every > 0 ? std::optional<std::size_t>{every} : std::nullopt;
        }
      };

      if (item.contains("ComputeMoleculeProperties") && item["ComputeMoleculeProperties"].is_boolean() &&
          item["ComputeMoleculeProperties"].get<bool>())
      {
        MoleculePropertiesSettings settings{};
        readUnsigned("SampleMoleculePropertiesEvery", settings.sampleEvery);
        readWriteEvery("WriteMoleculePropertiesEvery", settings.writeEvery);
        readUnsigned("NumberOfBinsMoleculeProperties", settings.numberOfBins);
        readNumber("BondRangeMoleculeProperties", settings.bondRange);
        // Upper limit of the end-to-end distance histogram; defaults to the contour length between the
        // component's end-to-end atoms. Its bin count follows from the bin width (the range grows with
        // the chain length).
        readOptionalNumber("EndToEndRangeMoleculeProperties", settings.endToEndRange);
        readNumber("BinWidthEndToEndMoleculeProperties", settings.endToEndBinWidth);
        if (!(settings.endToEndBinWidth > 0.0))
        {
          throw std::runtime_error(
              std::format("[Input reader]: component '{}': 'BinWidthEndToEndMoleculeProperties' ({}) must be positive\n",
                          jsonComponentName, settings.endToEndBinWidth));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].moleculePropertiesSettings = settings;
        }
      }

      if (item.contains("ComputeMoleculeShape") && item["ComputeMoleculeShape"].is_boolean() &&
          item["ComputeMoleculeShape"].get<bool>())
      {
        MoleculeShapeSettings settings{};
        readUnsigned("SampleMoleculeShapeEvery", settings.sampleEvery);
        readWriteEvery("WriteMoleculeShapeEvery", settings.writeEvery);
        readUnsigned("NumberOfBinsMoleculeShape", settings.numberOfBins);
        // Uniform bead weights by default (the polymer-physics convention); optionally mass-weighted.
        if (item.contains("MassWeightedMoleculeShape") && item["MassWeightedMoleculeShape"].is_boolean())
        {
          settings.massWeighted = item["MassWeightedMoleculeShape"].get<bool>();
        }
        // Upper limit of the radius-of-gyration histogram; defaults to 0.6 times the contour length of
        // the bond-graph diameter of the component. Its bin count follows from the bin width.
        readOptionalNumber("RadiusOfGyrationRangeMoleculeShape", settings.radiusOfGyrationRange);
        readNumber("BinWidthRadiusOfGyrationMoleculeShape", settings.radiusOfGyrationBinWidth);
        if (!(settings.radiusOfGyrationBinWidth > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': 'BinWidthRadiusOfGyrationMoleculeShape' ({}) must be positive\n",
              jsonComponentName, settings.radiusOfGyrationBinWidth));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].moleculeShapeSettings = settings;
        }
      }

      if (item.contains("ComputeMoleculeBackbone") && item["ComputeMoleculeBackbone"].is_boolean() &&
          item["ComputeMoleculeBackbone"].get<bool>())
      {
        MoleculeBackboneSettings settings{};
        readUnsigned("SampleMoleculeBackboneEvery", settings.sampleEvery);
        readWriteEvery("WriteMoleculeBackboneEvery", settings.writeEvery);
        // Logarithmic wave-vector grid of the single-chain form factor [1/Angstrom].
        readUnsigned("NumberOfWaveVectorsMoleculeBackbone", settings.numberOfWaveVectors);
        readNumber("LowerLimitWaveVectorMoleculeBackbone", settings.waveVectorLowerLimit);
        readNumber("UpperLimitWaveVectorMoleculeBackbone", settings.waveVectorUpperLimit);
        if (settings.waveVectorLowerLimit <= 0.0 || settings.waveVectorUpperLimit <= settings.waveVectorLowerLimit)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: component '{}': 'LowerLimitWaveVectorMoleculeBackbone' ({}) must be positive and "
              "below 'UpperLimitWaveVectorMoleculeBackbone' ({})\n",
              jsonComponentName, settings.waveVectorLowerLimit, settings.waveVectorUpperLimit));
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].moleculeBackboneSettings = settings;
        }
      }

      if (item.contains("ComputeEndToEndACF") && item["ComputeEndToEndACF"].is_boolean() &&
          item["ComputeEndToEndACF"].get<bool>())
      {
        EndToEndACFSettings settings{};
        readUnsigned("SampleEndToEndACFEvery", settings.sampleEvery);
        readWriteEvery("WriteEndToEndACFEvery", settings.writeEvery);
        readUnsigned("NumberOfBlockElementsEndToEndACF", settings.numberOfBlockElements);
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].endToEndACFSettings = settings;
        }
      }

      // Explicit notation listing the properties as an array of the values for the particular systems
      // ========================================================================================================

      if (item.contains("FugacityCoefficient") && item["FugacityCoefficient"].is_array())
      {
        std::vector<double> fugacity_coefficients =
            parseList<double>(jsonNumberOfSystems, "FugacityCoefficient", item["FugacityCoefficient"]);
        // (checked as the single value is: not negative and finite, 0 for the equation of state)
        for (const double coefficient : fugacity_coefficients)
        {
          if (!isFiniteValue(coefficient) || !(coefficient >= 0.0))
          {
            throw std::runtime_error(std::format(
                "[Input reader]: component '{}': the values of 'FugacityCoefficient' must be positive and finite "
                "(0 for the equation of state), got {}\n",
                jsonComponentName, coefficient));
          }
        }
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          if (fugacity_coefficients[i] == 0.0) continue;
          jsonComponents[i][componentId].fugacityCoefficient = fugacity_coefficients[i];
          jsonComponents[i][componentId].fugacityCoefficientGiven = true;
        }
      }

      if (item.contains("IdealGasRosenbluthWeight") && item["IdealGasRosenbluthWeight"].is_array())
      {
        // The weight depends on the temperature. The drivers that replicate the one declared system over a ladder
        // of temperatures take the list as one value per temperature of the ladder (checked against it, and
        // handed to the replicas, by 'Preparation::prepareIdealGasReferences'); for systems that are declared one by
        // one it is one value per system.
        const bool replicatedOverALadder = simulationType == SimulationType::ParallelTempering ||
                                           simulationType == SimulationType::ParallelTemperingMolecularDynamics ||
                                           simulationType == SimulationType::HyperParallelTempering ||
                                           simulationType == SimulationType::ReweightedHistogram ||
                                           simulationType == SimulationType::ParallelTMMC;
        // (checked as the single value is: positive and finite)
        const auto requirePositiveWeights = [&jsonComponentName](const std::vector<double>& weights)
        {
          for (const double weight : weights)
          {
            if (!isFiniteValue(weight) || !(weight > 0.0))
            {
              throw std::runtime_error(std::format(
                  "[Input reader]: component '{}': the values of 'IdealGasRosenbluthWeight' must be positive and "
                  "finite, got {}\n",
                  jsonComponentName, weight));
            }
          }
        };
        if (replicatedOverALadder)
        {
          const std::vector<double> ladder =
              parseList<double>(item["IdealGasRosenbluthWeight"].size(), "IdealGasRosenbluthWeight",
                                item["IdealGasRosenbluthWeight"]);
          requirePositiveWeights(ladder);
          for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
          {
            jsonComponents[i][componentId].idealGasRosenbluthWeightLadder = ladder;
          }
        }
        else
        {
          std::vector<double> ideal_gas_rosenbluth_weight =
              parseList<double>(jsonNumberOfSystems, "IdealGasRosenbluthWeight", item["IdealGasRosenbluthWeight"]);
          requirePositiveWeights(ideal_gas_rosenbluth_weight);
          for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
          {
            jsonComponents[i][componentId].idealGasRosenbluthWeight = ideal_gas_rosenbluth_weight[i];
          }
        }
      }

      // (per system: the ideal-gas energy depends on the temperature; for a driver that replicates the one declared
      // system over a ladder of temperatures one value per temperature of the ladder, handed to the replicas by
      // 'Preparation::prepareIdealGasEnergies', which refuses one number for a flexible molecule there)
      if (item.contains("IdealGasEnergy") && item["IdealGasEnergy"].is_array())
      {
        const bool replicatedOverALadder = simulationType == SimulationType::ParallelTempering ||
                                           simulationType == SimulationType::ParallelTemperingMolecularDynamics ||
                                           simulationType == SimulationType::HyperParallelTempering ||
                                           simulationType == SimulationType::ReweightedHistogram ||
                                           simulationType == SimulationType::ParallelTMMC;
        if (replicatedOverALadder)
        {
          std::vector<double> ladder =
              parseList<double>(item["IdealGasEnergy"].size(), "IdealGasEnergy", item["IdealGasEnergy"]);
          for (double& energy : ladder) energy *= Units::KelvinToEnergy;
          for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
          {
            jsonComponents[i][componentId].idealGasEnergyLadder = ladder;
          }
        }
        else
        {
          const std::vector<double> ideal_gas_energies =
              parseList<double>(jsonNumberOfSystems, "IdealGasEnergy", item["IdealGasEnergy"]);
          for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
          {
            jsonComponents[i][componentId].idealGasEnergy = ideal_gas_energies[i] * Units::KelvinToEnergy;
          }
        }
      }

      if (item.contains("ChemicalPotential") && item["ChemicalPotential"].is_array())
      {
        const std::vector<double> chemicalPotentials =
            parseList<double>(jsonNumberOfSystems, "ChemicalPotential", item["ChemicalPotential"]);
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonChemicalPotentials[i][componentId] = chemicalPotentials[i];
        }
      }

      if (item.contains("MolFraction") && item["MolFraction"].is_array())
      {
        std::vector<double> mol_fractions = parseList<double>(jsonNumberOfSystems, "MolFraction", item["MolFraction"]);
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].molFraction = mol_fractions[i];
        }
      }

      if (item.contains("CreateNumberOfMolecules") && item["CreateNumberOfMolecules"].is_array())
      {
        // (checked element by element: a negative number of molecules wrapped around to an unsigned one)
        std::vector<std::size_t> initialNumberOfMolecule =
            parseCountList("CreateNumberOfMolecules", item["CreateNumberOfMolecules"]);
        if (initialNumberOfMolecule.empty())
        {
          throw std::runtime_error(
              "[Input reader]: key 'CreateNumberOfMolecules' needs at least one value, an empty list was given\n");
        }
        // as the other lists per system: the last value fills the systems that are not listed
        initialNumberOfMolecule.resize(jsonNumberOfSystems, initialNumberOfMolecule.back());
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonCreateNumberOfMolecules[i][componentId] = initialNumberOfMolecule[i];
        }
      }

      if (item.contains("LnPartitionFunction") && item["LnPartitionFunction"].is_array())
      {
        std::vector<double> ln_partition_functions =
            parseList<double>(jsonNumberOfSystems, "LnPartitionFunction", item["LnPartitionFunction"]);
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].lnPartitionFunction = ln_partition_functions[i];
        }
      }
      else if (item.contains("LnPartitionFunction") && item["LnPartitionFunction"].is_number())
      {
        const double lnPartitionFunction = item["LnPartitionFunction"].get<double>();
        for (std::size_t i = 0; i != jsonNumberOfSystems; ++i)
        {
          jsonComponents[i][componentId].lnPartitionFunction = lnPartitionFunction;
        }
      }
      // "auto" computes ln(q/V) from the embedded thermochemical databases using the component
      // name; any other string is used as the species name for the lookup. The value is evaluated
      // at the 'ExternalTemperature' of each system. The database is selected per system with
      // 'ThermochemicalDatabase' (default: "NASA", NASA polynomials with JANAF fallback).
      else if (item.contains("LnPartitionFunction") && item["LnPartitionFunction"].is_string())
      {
        std::string speciesName = item["LnPartitionFunction"].get<std::string>();
        if (caseInSensStringCompare(speciesName, "auto"))
        {
          speciesName = jsonComponentName;
        }
        jsonLnPartitionFunctionSpecies[componentId] = speciesName;
      }

      componentId++;
    }
  }

  // Coordinate restart JSON stores whole-molecule positions only.  Reject every
  // component option that would make System allocate an additional fractional
  // molecule before EnergyEvaluation gets a chance to validate the snapshot.
  if (simulationType == SimulationType::EnergyEvaluation)
  {
    const std::array fractionalComponentMoves{
        std::pair{Move::Types::SwapCFCMC, "CFCMC_SwapProbability"},
        std::pair{Move::Types::SwapCBCFCMC, "CFCMC_CBMC_SwapProbability"},
        std::pair{Move::Types::WidomCFCMC, "CFCMC_WidomProbability"},
        std::pair{Move::Types::WidomCBCFCMC, "CFCMC_CBMC_WidomProbability"},
        std::pair{Move::Types::GibbsSwapCFCMC, "GibbsSwapCFCMCProbability"},
        std::pair{Move::Types::GibbsSwapCBCFCMC, "GibbsSwapCBCFCMCProbability"},
        std::pair{Move::Types::GibbsConventionalCFCMC, "GibbsConventionalCFCMCProbability"},
        std::pair{Move::Types::GibbsConventionalCBCFCMC, "GibbsConventionalCBCFCMCProbability"},
        std::pair{Move::Types::PairSwapCFCMC, "CFCMC_PairSwapProbability"},
        std::pair{Move::Types::PairSwapCBCFCMC, "CFCMC_CBMC_PairSwapProbability"},
        std::pair{Move::Types::GroupSwapCFCMC, "CFCMC_GroupSwapProbability"},
        std::pair{Move::Types::GroupSwapCBCFCMC, "CFCMC_CBMC_GroupSwapProbability"}};

    for (std::size_t systemId = 0; systemId < jsonComponents.size(); ++systemId)
    {
      for (std::size_t componentId = 0; componentId < jsonComponents[systemId].size(); ++componentId)
      {
        const Component& component = jsonComponents[systemId][componentId];
        if (component.fixedLambdaBin.has_value())
        {
          throw std::runtime_error(
              std::format("[Input reader]: system {} component '{}' EnergyEvaluation cannot use 'LambdaBinIndex'; "
                          "coordinate restart JSON does not store fractional-molecule state",
                          systemId, component.name));
        }

        for (const auto& [move, keyword] : fractionalComponentMoves)
        {
          if (component.mc_moves_probabilities.getProbability(move) > 0.0)
          {
            throw std::runtime_error(
                std::format("[Input reader]: system {} component '{}' EnergyEvaluation cannot use '{}'; "
                            "coordinate restart JSON does not store fractional-molecule state",
                            systemId, component.name, keyword));
          }
        }
      }
    }
  }

  if (parsed_data.contains("Systems"))
  {
    const MBXRunDescription mbxRun{.monteCarlo = simulationType == SimulationType::MonteCarlo,
                                   .transitionMatrix = simulationType == SimulationType::MonteCarloTransitionMatrix,
                                   .energyEvaluation = simulationType == SimulationType::EnergyEvaluation,
                                   .minimization = simulationType == SimulationType::Minimization,
                                   .restartFromBinary = restartFromBinary,
                                   .writeBinaryRestartEvery = writeBinaryRestartEvery,
                                   .numberOfSystems = jsonNumberOfSystems};
    for (std::size_t systemId = 0; auto& [key, supplied] : parsed_data["Systems"].items())
    {
      // Expand optional execution defaults without modifying the original input.
      auto value = supplied;
      MCMoveProbabilities mc_moves_probabilities{};

      CIFReader::UseChargesFrom useChargesFrom{CIFReader::UseChargesFrom::PseudoAtoms};
      if (value.contains("UseChargesFrom"))
      {
        // a value that is not one of the known sources used to fall back to the pseudo-atom charges without a word (as
        // did a value that was not a string), which in a charge-equilibration set-up are all zero
        if (!value["UseChargesFrom"].is_string())
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'UseChargesFrom' must be a string; expected 'PseudoAtoms', 'CIF_File', "
                          "'ChargeEquilibration', 'PACMAN', 'PACMAN_DDEC6', 'PACMAN_Bader', 'PACMAN_CM5' or "
                          "'PACMAN_REPEAT'\n"));
        }
        std::string useChargesFromString = value["UseChargesFrom"].get<std::string>();

        // the misspelt form is kept, since it was the only one accepted for a while
        if (caseInSensStringCompare(useChargesFromString, "PseudoAtoms") ||
            caseInSensStringCompare(useChargesFromString, "PsuedoAtoms"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PseudoAtoms;
        }
        else if (caseInSensStringCompare(useChargesFromString, "CIF_File"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::CIF_File;
        }
        else if (caseInSensStringCompare(useChargesFromString, "ChargeEquilibration"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::ChargeEquilibration;
        }
        else if (caseInSensStringCompare(useChargesFromString, "PACMAN"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PACMAN;
        }
        else if (caseInSensStringCompare(useChargesFromString, "PACMAN_DDEC6") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN-DDEC6") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN_DDEC") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN-DDEC"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PACMAN_DDEC6;
        }
        else if (caseInSensStringCompare(useChargesFromString, "PACMAN_Bader") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN-Bader"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PACMAN_Bader;
        }
        else if (caseInSensStringCompare(useChargesFromString, "PACMAN_CM5") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN-CM5"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PACMAN_CM5;
        }
        else if (caseInSensStringCompare(useChargesFromString, "PACMAN_REPEAT") ||
                 caseInSensStringCompare(useChargesFromString, "PACMAN-REPEAT"))
        {
          useChargesFrom = CIFReader::UseChargesFrom::PACMAN_REPEAT;
        }
        else
        {
          throw std::runtime_error(
              std::format("[Input reader]: unknown 'UseChargesFrom' '{}'; expected 'PseudoAtoms', 'CIF_File', "
                          "'ChargeEquilibration', 'PACMAN', 'PACMAN_DDEC6', 'PACMAN_Bader', 'PACMAN_CM5' or "
                          "'PACMAN_REPEAT'\n",
                          useChargesFromString));
        }
      }

      auto parsePACMANModelKey = [&](const char* keyName) -> std::optional<CIFReader::UseChargesFrom>
      {
        if (!value.contains(keyName)) return std::nullopt;
        if (!value[keyName].is_string())
        {
          throw std::runtime_error(std::format(
              "[Input reader]: '{}' must be a string; expected 'DDEC6', 'Bader', 'CM5' or 'REPEAT'\n", keyName));
        }
        const std::string modelString = value[keyName].get<std::string>();
        const auto parsedModel = CIFReader::pacmanModelFromString(modelString);
        if (!parsedModel.has_value())
        {
          throw std::runtime_error(
              std::format("[Input reader]: unknown '{}' '{}'; expected 'DDEC6', 'Bader', 'CM5' or 'REPEAT'\n", keyName,
                          modelString));
        }
        return parsedModel;
      };

      const auto pacmanChargeType = parsePACMANModelKey("PACMANChargeType");
      const auto pacmanModelAlias = parsePACMANModelKey("PACMANModel");
      if (pacmanChargeType.has_value() && pacmanModelAlias.has_value() && *pacmanChargeType != *pacmanModelAlias)
      {
        throw std::runtime_error("[Input reader]: conflicting 'PACMANChargeType' and 'PACMANModel'\n");
      }
      if (const auto requestedPACMAN = pacmanChargeType.has_value() ? pacmanChargeType : pacmanModelAlias;
          requestedPACMAN.has_value())
      {
        const char* usedKey = pacmanChargeType.has_value() ? "PACMANChargeType" : "PACMANModel";
        if (!CIFReader::isPACMAN(useChargesFrom))
        {
          throw std::runtime_error(
              std::format("[Input reader]: '{}' requires 'UseChargesFrom' to select PACMAN\n", usedKey));
        }
        if (useChargesFrom == CIFReader::UseChargesFrom::PACMAN)
        {
          useChargesFrom = *requestedPACMAN;
        }
        else if (useChargesFrom != *requestedPACMAN)
        {
          throw std::runtime_error(std::format("[Input reader]: conflicting 'UseChargesFrom' ('{}') and '{}'\n",
                                               CIFReader::useChargesFromName(useChargesFrom), usedKey));
        }
      }

      if (value.contains("VolumeMoveProbability") && value["VolumeMoveProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::VolumeChange, value["VolumeMoveProbability"].get<double>());
      }

      if (value.contains("AnisotropicVolumeMoveProbability") && value["AnisotropicVolumeMoveProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::AnisotropicVolumeChange,
                                              value["AnisotropicVolumeMoveProbability"].get<double>());
      }

      if (value.contains("GibbsVolumeMoveProbability") && value["GibbsVolumeMoveProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::GibbsVolume,
                                              value["GibbsVolumeMoveProbability"].get<double>());
      }

      // With 'SimulationType': 'ParallelTempering' the swaps are performed by the driver at the
      // barrier synchronization points ('ParallelTemperingSwapEvery'); the in-cycle cross-system
      // swap move is not available there (each replica thread only owns its own system).
      if (value.contains("ParallelTemperingSwapProbability") && value["ParallelTemperingSwapProbability"].is_number() &&
          simulationType != SimulationType::ParallelTempering &&
          simulationType != SimulationType::ParallelTemperingMolecularDynamics &&
          simulationType != SimulationType::HyperParallelTempering &&
          simulationType != SimulationType::ReweightedHistogram)
      {
        mc_moves_probabilities.setProbability(Move::Types::ParallelTempering,
                                              value["ParallelTemperingSwapProbability"].get<double>());
      }
      if (value.contains("HybridMCProbability") && value["HybridMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::HybridMC, value["HybridMCProbability"].get<double>());
      }
      if (value.contains("CrossLinkSwapProbability") && value["CrossLinkSwapProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::CrossLinkSwap,
                                              value["CrossLinkSwapProbability"].get<double>());
      }
      if (value.contains("CrossLinkFormationProbability") && value["CrossLinkFormationProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::CrossLinkFormationScission,
                                              value["CrossLinkFormationProbability"].get<double>());
      }
      if (value.contains("CrossLinkExchangeProbability") && value["CrossLinkExchangeProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::CrossLinkExchange,
                                              value["CrossLinkExchangeProbability"].get<double>());
      }

      if (value.contains("TranslationSmartMCAllProbability") && value["TranslationSmartMCAllProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::TranslationSmartMCAll,
                                              value["TranslationSmartMCAllProbability"].get<double>());
      }
      // Backward-compatible alias for the renamed TranslationSmartMCAllProbability keyword.
      if (value.contains("ForceBiasTranslationAllProbability") &&
          value["ForceBiasTranslationAllProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::TranslationSmartMCAll,
                                              value["ForceBiasTranslationAllProbability"].get<double>());
      }

      if (value.contains("RotationSmartMCAllProbability") && value["RotationSmartMCAllProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::RotationSmartMCAll,
                                              value["RotationSmartMCAllProbability"].get<double>());
      }

      if (value.contains("ReactionCBMCProbability") && value["ReactionCBMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::ReactionCBMC,
                                              value["ReactionCBMCProbability"].get<double>());
      }

      if (value.contains("ReactionConventionalCFCMCProbability") &&
          value["ReactionConventionalCFCMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::ReactionConventionalCFCMC,
                                              value["ReactionConventionalCFCMCProbability"].get<double>());
      }

      if (value.contains("ReactionConventionalCBCFCMCProbability") &&
          value["ReactionConventionalCBCFCMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::ReactionConventionalCBCFCMC,
                                              value["ReactionConventionalCBCFCMCProbability"].get<double>());
      }

      if (value.contains("ReactionCFCMCProbability") && value["ReactionCFCMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::ReactionCFCMC,
                                              value["ReactionCFCMCProbability"].get<double>());
      }

      if (value.contains("ReactionCBCFCMCProbability") && value["ReactionCBCFCMCProbability"].is_number())
      {
        mc_moves_probabilities.setProbability(Move::Types::ReactionCBCFCMC,
                                              value["ReactionCBCFCMCProbability"].get<double>());
      }

      if (value.contains("Reactions") && value["Reactions"].is_array())
      {
        // The three lambda settings of the reaction moves, for all reactions here and per reaction below, held to
        // the ranges the Python interface holds them to: a maximum change in (0, 1] and a switch point in [0, 1].
        // They were taken as they came (and one that is not a number was passed over): a switch point above one
        // leaves the serial moves changing lambda for good, with no reaction ever made, and a maximum change that
        // is huge overflows the integer of the bin the new lambda is drawn in.
        const auto lambdaSetting = [](const auto& item, const char* key, double fallback, bool zeroAllowed,
                                      const std::string& where)
        {
          if (!item.contains(key)) return fallback;
          if (!item[key].is_number())
          {
            throw std::runtime_error(std::format("[Input reader]: {}'{}' must be a number\n", where, key));
          }
          const double read = item[key].template get<double>();
          if (!isFiniteValue(read) || !(read <= 1.0) || !(zeroAllowed ? read >= 0.0 : read > 0.0))
          {
            throw std::runtime_error(std::format("[Input reader]: {}'{}' must be in {}, got {}\n", where, key,
                                                 zeroAllowed ? "[0, 1]" : "(0, 1]", read));
          }
          return read;
        };
        const double defaultMaximumLambdaChange =
            lambdaSetting(value, "MaximumReactionLambdaChange", 0.3, false, std::string{});
        const double defaultMaximumLambdaChangeProducts =
            lambdaSetting(value, "MaximumReactionLambdaChangeProducts", 0.3, false, std::string{});
        const double defaultLambdaSwitchPoint = lambdaSetting(value, "LambdaSwitchPoint", 0.3, true, std::string{});

        // Each reaction is driven by one reaction move, declared per reaction with the "Move" key.
        // The serial moves are ReactionCFCMC and ReactionCBCFCMC, the parallel moves the 'conventional'
        // variants. When the enabled reaction moves are unambiguous the "Move" key may be omitted.
        const bool serialRxCFCEnabled = mc_moves_probabilities.getProbability(Move::Types::ReactionCFCMC) > 0.0 ||
                                        mc_moves_probabilities.getProbability(Move::Types::ReactionCBCFCMC) > 0.0;
        const bool parallelRxCFCEnabled =
            mc_moves_probabilities.getProbability(Move::Types::ReactionConventionalCFCMC) > 0.0 ||
            mc_moves_probabilities.getProbability(Move::Types::ReactionConventionalCBCFCMC) > 0.0;
        const std::array reactionMoves{Move::Types::ReactionCBMC, Move::Types::ReactionCFCMC,
                                       Move::Types::ReactionCBCFCMC, Move::Types::ReactionConventionalCFCMC,
                                       Move::Types::ReactionConventionalCBCFCMC};
        std::vector<Move::Types> enabledReactionMoves;
        for (const Move::Types reactionMove : reactionMoves)
        {
          if (mc_moves_probabilities.getProbability(reactionMove) > 0.0)
          {
            enabledReactionMoves.push_back(reactionMove);
          }
        }

        const auto parseReactionMove = [](const std::string& moveName) -> std::optional<Move::Types>
        {
          if (moveName == "ReactionCBMC") return Move::Types::ReactionCBMC;
          if (moveName == "ReactionCFCMC") return Move::Types::ReactionCFCMC;
          if (moveName == "ReactionCBCFCMC") return Move::Types::ReactionCBCFCMC;
          if (moveName == "ReactionConventionalCFCMC") return Move::Types::ReactionConventionalCFCMC;
          if (moveName == "ReactionConventionalCBCFCMC") return Move::Types::ReactionConventionalCBCFCMC;
          return std::nullopt;
        };

        std::size_t reactionId = 0;
        for (const auto& reactionItem : value["Reactions"])
        {
          if (!reactionItem.contains("Reactants") || !reactionItem.contains("Products"))
          {
            throw std::runtime_error(
                std::format("[Input reader]: each reaction must contain 'Reactants' and 'Products'\n"));
          }
          // (the stoichiometric coefficients per component, checked element by element: a negative or a fractional
          // coefficient was converted to an unsigned integer without a word)
          std::vector<std::size_t> reactantCounts = parseCountList("Reactants", reactionItem["Reactants"]);
          std::vector<std::size_t> productCounts = parseCountList("Products", reactionItem["Products"]);
          // A reaction takes at least one molecule and gives at least one, as the Python interface asks. Only the
          // reaction with no molecule on both sides was refused: one with molecules on one side only went through,
          // with fractional molecules of its one side that no reaction ever turns into anything (the moves have
          // no other side to couple them to), and are counted in the ensemble all the same.
          const auto isZero = [](std::size_t count) { return count == 0; };
          if (std::ranges::all_of(reactantCounts, isZero) || std::ranges::all_of(productCounts, isZero))
          {
            throw std::runtime_error(std::format(
                "[Input reader]: reaction {}: a reaction takes at least one molecule and gives at least one (all "
                "stoichiometric coefficients of 'Reactants' or of 'Products' are zero)\n",
                reactionId));
          }
          Reaction reaction(reactionId, std::move(reactantCounts), std::move(productCounts));
          const std::string where = std::format("reaction {}: ", reactionId);
          reaction.maximumLambdaChange =
              lambdaSetting(reactionItem, "MaximumReactionLambdaChange", defaultMaximumLambdaChange, false, where);
          reaction.maximumLambdaChangeProducts = lambdaSetting(reactionItem, "MaximumReactionLambdaChangeProducts",
                                                               defaultMaximumLambdaChangeProducts, false, where);
          reaction.lambdaSwitchPoint =
              lambdaSetting(reactionItem, "LambdaSwitchPoint", defaultLambdaSwitchPoint, true, where);

          if (reactionItem.contains("Move"))
          {
            if (!reactionItem["Move"].is_string())
            {
              throw std::runtime_error(
                  std::format("[Input reader]: reaction {} key 'Move' must be a string\n", reactionId));
            }
            const std::string moveName = reactionItem["Move"].get<std::string>();
            const std::optional<Move::Types> parsedMove = parseReactionMove(moveName);
            if (!parsedMove.has_value())
            {
              throw std::runtime_error(
                  std::format("[Input reader]: reaction {} has unknown 'Move' value '{}'; valid values are "
                              "'ReactionCBMC', 'ReactionCFCMC', 'ReactionCBCFCMC', 'ReactionConventionalCFCMC', "
                              "'ReactionConventionalCBCFCMC'\n",
                              reactionId, moveName));
            }
            reaction.reactionMove = parsedMove.value();
          }
          else if (enabledReactionMoves.size() > 1)
          {
            throw std::runtime_error(
                std::format("[Input reader]: multiple reaction moves are enabled; reaction {} must declare "
                            "which exact move drives it with the 'Move' key\n",
                            reactionId));
          }
          else if (enabledReactionMoves.size() == 1)
          {
            reaction.reactionMove = enabledReactionMoves.front();
          }
          else
          {
            reaction.reactionMove = Move::Types::ReactionCBMC;
          }

          if (reaction.isSerialRxCFC() && !serialRxCFCEnabled)
          {
            throw std::runtime_error(
                std::format("[Input reader]: reaction {} declares serial move '{}' but neither "
                            "'ReactionCFCMCProbability' nor 'ReactionCBCFCMCProbability' is set\n",
                            reactionId, Move::moveNames[std::to_underlying(reaction.reactionMove)]));
          }
          if (reaction.isParallelRxCFC() && !parallelRxCFCEnabled)
          {
            throw std::runtime_error(
                std::format("[Input reader]: reaction {} declares parallel move '{}' but neither "
                            "'ReactionConventionalCFCMCProbability' nor 'ReactionConventionalCBCFCMCProbability' "
                            "is set\n",
                            reactionId, Move::moveNames[std::to_underlying(reaction.reactionMove)]));
          }
          if (mc_moves_probabilities.getProbability(reaction.reactionMove) <= 0.0 && !enabledReactionMoves.empty())
          {
            throw std::runtime_error(
                std::format("[Input reader]: reaction {} declares move '{}' but its probability is not enabled\n",
                            reactionId, Move::moveNames[std::to_underlying(reaction.reactionMove)]));
          }

          jsonReactions[systemId].push_back(reaction);
          ++reactionId;
        }
      }

      if (simulationType == SimulationType::EnergyEvaluation)
      {
        const std::array fractionalReactionMoves{
            std::pair{Move::Types::ReactionConventionalCFCMC, "ReactionConventionalCFCMCProbability"},
            std::pair{Move::Types::ReactionConventionalCBCFCMC, "ReactionConventionalCBCFCMCProbability"},
            std::pair{Move::Types::ReactionCFCMC, "ReactionCFCMCProbability"},
            std::pair{Move::Types::ReactionCBCFCMC, "ReactionCBCFCMCProbability"}};
        for (const auto& [move, keyword] : fractionalReactionMoves)
        {
          if (mc_moves_probabilities.getProbability(move) > 0.0)
          {
            throw std::runtime_error(
                std::format("[Input reader]: system {} EnergyEvaluation cannot use '{}'; coordinate restart JSON "
                            "does not store fractional-reaction state",
                            systemId, keyword));
          }
        }
      }

      if (!value.contains("Type"))
      {
        throw std::runtime_error(
            std::format("[Input reader]: system must have a key 'Type' with value 'Box' or 'Framework'\n"));
      }
      std::string typeString = value["Type"].get<std::string>();

      bool writeEnergyLog{false};
      bool computeZeroLoadingHeatOfAdsorption{false};

      MBXSystemInput mbxInput;
      mbxInput.parse(value, mbxRun, inputDirectory);
      if (mbxInput.trackInductionFraction) trackMBXInductionFraction = mbxInput.trackInductionFraction;
      if (mbxInput.blockWasteRecycling) mbxBlockWasteRecycling = mbxInput.blockWasteRecycling;

      if (value.contains("PrintEnergyTerms") && !value["PrintEnergyTerms"].is_boolean())
      {
        throw std::runtime_error("[Input reader]: 'PrintEnergyTerms' must be a boolean");
      }
      if (value.contains("WriteEnergyLog") && !value["WriteEnergyLog"].is_boolean())
      {
        throw std::runtime_error("[Input reader]: 'WriteEnergyLog' must be a boolean");
      }
      if (value.contains("PrintEnergyTerms") && value.contains("WriteEnergyLog") &&
          value["PrintEnergyTerms"].get<bool>() != value["WriteEnergyLog"].get<bool>())
      {
        throw std::runtime_error(
            "[Input reader]: 'PrintEnergyTerms' and legacy alias 'WriteEnergyLog' must not disagree");
      }
      if (value.contains("PrintEnergyTerms"))
      {
        writeEnergyLog = value["PrintEnergyTerms"].get<bool>();
      }
      else if (value.contains("WriteEnergyLog"))
      {
        writeEnergyLog = value["WriteEnergyLog"].get<bool>();
      }
      if (value.contains("ComputeZeroLoadingHeatOfAdsorption"))
      {
        if (!value["ComputeZeroLoadingHeatOfAdsorption"].is_boolean())
        {
          throw std::runtime_error(
              "[Input reader]: 'ComputeZeroLoadingHeatOfAdsorption' must be a boolean");
        }
        computeZeroLoadingHeatOfAdsorption = value["ComputeZeroLoadingHeatOfAdsorption"].get<bool>();
      }

      EnergyBiasSettings parsedEnergyBias{};
      bool energyBiasSpecified = false;
      if (value.contains("UseEnergyBias"))
      {
        if (!value["UseEnergyBias"].is_boolean())
        {
          throw std::runtime_error("[Input reader]: 'UseEnergyBias' must be a boolean");
        }
        parsedEnergyBias.enabled = value["UseEnergyBias"].get<bool>();
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasMode"))
      {
        if (!value["EnergyBiasMode"].is_string())
        {
          throw std::runtime_error(
              "[Input reader]: 'EnergyBiasMode' must be a string ('Auto', 'Classical', 'MBX', or 'MBXFull')");
        }
        const std::string modeStr = value["EnergyBiasMode"].get<std::string>();
        if (caseInSensStringCompare(modeStr, "Auto"))
        {
          parsedEnergyBias.mode = EnergyBiasMode::Auto;
        }
        else if (caseInSensStringCompare(modeStr, "Classical"))
        {
          parsedEnergyBias.mode = EnergyBiasMode::Classical;
        }
        else if (caseInSensStringCompare(modeStr, "MBX") || caseInSensStringCompare(modeStr, "MBXDirectPolarization") ||
                 caseInSensStringCompare(modeStr, "DirectPolarization"))
        {
          parsedEnergyBias.mode = EnergyBiasMode::MBXDirectPolarization;
        }
        else if (caseInSensStringCompare(modeStr, "MBXFull"))
        {
          parsedEnergyBias.mode = EnergyBiasMode::MBXFull;
        }
        else
        {
          throw std::runtime_error(std::format(
              "[Input reader]: unknown 'EnergyBiasMode' '{}'; expected 'Auto', 'Classical', 'MBX', or 'MBXFull'",
              modeStr));
        }
        if (!mbxInput.enabled && (parsedEnergyBias.mode == EnergyBiasMode::MBXDirectPolarization ||
                                  parsedEnergyBias.mode == EnergyBiasMode::MBXFull))
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'EnergyBiasMode' '{}' requires 'UseMBX: true' in Systems[]", modeStr));
        }
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasSpacing"))
      {
        if (!value["EnergyBiasSpacing"].is_number())
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasSpacing' must be a positive number [Angstrom]");
        }
        const double ebSpacing = value["EnergyBiasSpacing"].get<double>();
        if (!isFiniteValue(ebSpacing) || !(ebSpacing > 0.0))
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasSpacing' must be positive and finite");
        }
        parsedEnergyBias.spacing = ebSpacing;
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasGridSize"))
      {
        if (!value["EnergyBiasGridSize"].is_array() || value["EnergyBiasGridSize"].size() != 3)
        {
          throw std::runtime_error(
              "[Input reader]: 'EnergyBiasGridSize' must be an array of 3 positive integers [Nx, Ny, Nz]");
        }
        uint3 ebGridSize{};
        for (int ebAxis = 0; ebAxis < 3; ++ebAxis)
        {
          if (!value["EnergyBiasGridSize"][static_cast<std::size_t>(ebAxis)].is_number_integer())
          {
            throw std::runtime_error("[Input reader]: 'EnergyBiasGridSize' entries must be positive integers");
          }
          const std::int64_t ebGridDim =
              value["EnergyBiasGridSize"][static_cast<std::size_t>(ebAxis)].get<std::int64_t>();
          if (ebGridDim < 1)
          {
            throw std::runtime_error("[Input reader]: 'EnergyBiasGridSize' entries must be at least 1");
          }
          // (a count that does not fit, or a product that overflows the voxel index, would be read silently wrong)
          if (ebGridDim > (std::int64_t{1} << 16))
          {
            throw std::runtime_error("[Input reader]: 'EnergyBiasGridSize' entries must be at most 65536");
          }
          ebGridSize[ebAxis] = static_cast<std::size_t>(ebGridDim);
        }
        if (static_cast<std::uint64_t>(ebGridSize.x) * static_cast<std::uint64_t>(ebGridSize.y) *
                static_cast<std::uint64_t>(ebGridSize.z) >
            (std::uint64_t{1} << 30))
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasGridSize' holds more than 2^30 voxels");
        }
        parsedEnergyBias.gridSize = ebGridSize;
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasOrientations"))
      {
        if (!value["EnergyBiasOrientations"].is_number_integer())
        {
          throw std::runtime_error(
              "[Input reader]: 'EnergyBiasOrientations' must be a non-negative integer (0 = auto)");
        }
        const std::int64_t nOrient = value["EnergyBiasOrientations"].get<std::int64_t>();
        if (nOrient < 0)
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasOrientations' must be non-negative");
        }
        parsedEnergyBias.numberOfOrientations = static_cast<std::size_t>(nOrient);
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasTempering"))
      {
        if (!value["EnergyBiasTempering"].is_number())
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasTempering' must be a number in (0, 1]");
        }
        const double tempScale = value["EnergyBiasTempering"].get<double>();
        if (!isFiniteValue(tempScale) || !(tempScale > 0.0) || tempScale > 1.0)
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasTempering' must lie in (0, 1]");
        }
        parsedEnergyBias.tempering = tempScale;
        parsedEnergyBias.temperingSpecified = true;
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasFloor"))
      {
        if (!value["EnergyBiasFloor"].is_number())
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasFloor' must be a number in (0, 1]");
        }
        const double floorVal = value["EnergyBiasFloor"].get<double>();
        if (!isFiniteValue(floorVal) || !(floorVal > 0.0) || floorVal > 1.0)
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasFloor' must lie in (0, 1]");
        }
        parsedEnergyBias.floorFraction = floorVal;
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasEnvelope"))
      {
        if (!value["EnergyBiasEnvelope"].is_boolean())
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasEnvelope' must be a boolean");
        }
        parsedEnergyBias.boundaryEnvelope = value["EnergyBiasEnvelope"].get<bool>();
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasRebuildEvery"))
      {
        if (!value["EnergyBiasRebuildEvery"].is_number_integer())
        {
          throw std::runtime_error(
              "[Input reader]: 'EnergyBiasRebuildEvery' must be a non-negative integer (0 = static initial grid)");
        }
        const std::int64_t ebRebuildEvery = value["EnergyBiasRebuildEvery"].get<std::int64_t>();
        if (ebRebuildEvery < 0)
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasRebuildEvery' must be non-negative");
        }
        parsedEnergyBias.rebuildEveryFrameworkMoves = static_cast<std::size_t>(ebRebuildEvery);
        energyBiasSpecified = true;
      }
      if (value.contains("EnergyBiasRebuildDrift"))
      {
        if (!value["EnergyBiasRebuildDrift"].is_number())
        {
          throw std::runtime_error(
              "[Input reader]: 'EnergyBiasRebuildDrift' must be a non-negative number [Angstrom] (0 = disabled)");
        }
        const double ebRebuildDrift = value["EnergyBiasRebuildDrift"].get<double>();
        if (!isFiniteValue(ebRebuildDrift) || ebRebuildDrift < 0.0)
        {
          throw std::runtime_error("[Input reader]: 'EnergyBiasRebuildDrift' must be non-negative and finite");
        }
        parsedEnergyBias.rebuildRMSDrift = ebRebuildDrift;
        energyBiasSpecified = true;
      }
      // Parallel tempering / hyper-parallel tempering: the temperature ladder; the single declared
      // system is replicated by the driver into one replica per temperature (each in its own thread)
      if (value.contains("ExternalTemperatures") && value["ExternalTemperatures"].is_array())
      {
        if (simulationType != SimulationType::ParallelTempering &&
            simulationType != SimulationType::ParallelTemperingMolecularDynamics &&
            simulationType != SimulationType::HyperParallelTempering &&
            simulationType != SimulationType::ReweightedHistogram && simulationType != SimulationType::ParallelTMMC)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalTemperatures' (a temperature ladder) is only valid for "
                          "'SimulationType': 'ParallelTempering', 'ParallelTemperingMolecularDynamics', "
                          "'HyperParallelTempering', 'ReweightedHistogram' or 'ParallelTMMC'; use "
                          "'ExternalTemperature' instead\n"));
        }
        parallelTemperingTemperatures = value["ExternalTemperatures"].get<std::vector<double>>();
        if ((simulationType == SimulationType::ParallelTempering ||
             simulationType == SimulationType::ParallelTemperingMolecularDynamics) &&
            parallelTemperingTemperatures.size() < 2)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalTemperatures' must contain at least two temperatures\n"));
        }
        if (parallelTemperingTemperatures.empty())
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalTemperatures' must contain at least one temperature\n"));
        }
        if (std::ranges::any_of(parallelTemperingTemperatures, [](double T) { return !(T > 0.0); }))
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalTemperatures' must all be positive [K]\n"));
        }
        if (std::ranges::adjacent_find(parallelTemperingTemperatures, std::greater_equal<double>{}) !=
            parallelTemperingTemperatures.end())
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalTemperatures' must be sorted in strictly increasing order "
                          "(swaps are attempted between neighboring temperatures)\n"));
        }
      }

      // Solute tempering (REST2-style Hamiltonian replica exchange): the solute component and the
      // ladder of effective solute temperatures; replica k scales the solute-solute (and intramolecular)
      // interactions by lambda_k = T_k / T_eff,k and the solute-solvent interactions by sqrt(lambda_k)
      if (value.contains("SoluteTemperingComponent") || value.contains("SoluteTemperingTemperatures"))
      {
        if (simulationType != SimulationType::ParallelTempering)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingComponent' and 'SoluteTemperingTemperatures' (solute "
                          "tempering, REST2) are only valid for 'SimulationType': 'ParallelTempering'\n"));
        }
        if (!value.contains("SoluteTemperingComponent") || !value["SoluteTemperingComponent"].is_string())
        {
          throw std::runtime_error(
              std::format("[Input reader]: solute tempering requires the key 'SoluteTemperingComponent' with the "
                          "name of the solute component\n"));
        }
        if (!value.contains("SoluteTemperingTemperatures") || !value["SoluteTemperingTemperatures"].is_array())
        {
          throw std::runtime_error(
              std::format("[Input reader]: solute tempering requires the key 'SoluteTemperingTemperatures' with a "
                          "sorted list of at least two effective solute temperatures\n"));
        }
        soluteTemperingComponent = value["SoluteTemperingComponent"].get<std::string>();
        soluteTemperingTemperatures = value["SoluteTemperingTemperatures"].get<std::vector<double>>();
        if (soluteTemperingTemperatures.size() < 2)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingTemperatures' must contain at least two temperatures\n"));
        }
        if (!std::ranges::is_sorted(soluteTemperingTemperatures))
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingTemperatures' must be sorted in increasing order (swaps "
                          "are attempted between neighboring replicas)\n"));
        }
        if (std::ranges::any_of(soluteTemperingTemperatures, [](double T) { return T <= 0.0; }))
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingTemperatures' must be positive\n"));
        }
        if (!parallelTemperingTemperatures.empty() &&
            parallelTemperingTemperatures.size() != soluteTemperingTemperatures.size())
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingTemperatures' ({} entries) and 'ExternalTemperatures' "
                          "({} entries) must have the same length (one replica per entry); omit "
                          "'ExternalTemperatures' to run all replicas at 'ExternalTemperature'\n",
                          soluteTemperingTemperatures.size(), parallelTemperingTemperatures.size()));
        }
        if (parallelTemperingTemperatures.empty() && !value.contains("ExternalTemperature"))
        {
          throw std::runtime_error(
              std::format("[Input reader]: solute tempering without 'ExternalTemperatures' requires "
                          "'ExternalTemperature' (the common thermostat temperature of all replicas)\n"));
        }
      }

      // Hyper-parallel tempering / WHAM: the pressure ladder (in Pa, converted to per-component fugacities
      // internally through the Peng-Robinson equation of state); combined with the temperature ladder
      // the single declared system is replicated into one replica per (temperature, pressure) point.
      // With 'ComputeBET', the string "auto" (or omitting the key) places a log-spaced ladder from the
      // nitrogen Henry limit to P0 after the system exists.
      if (value.contains("ExternalPressures"))
      {
        if (simulationType != SimulationType::HyperParallelTempering &&
            simulationType != SimulationType::ReweightedHistogram)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalPressures' (a pressure ladder) is only valid for "
                          "'SimulationType': 'HyperParallelTempering' or 'ReweightedHistogram'; use "
                          "'ExternalPressure' instead\n"));
        }
        if (jsonIsAuto(value["ExternalPressures"]))
        {
          if (simulationType != SimulationType::ReweightedHistogram)
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'ExternalPressures': 'auto' is only valid for "
                            "'SimulationType': 'ReweightedHistogram' with 'ComputeBET': true\n"));
          }
          if (!computeBET)
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'ExternalPressures': 'auto' places a nitrogen BET pressure "
                            "ladder from a Henry coefficient to P0; it is only valid with 'ComputeBET': true\n"));
          }
          autoExternalPressures = true;
        }
        else if (value["ExternalPressures"].is_array())
        {
          parallelTemperingPressures = value["ExternalPressures"].get<std::vector<double>>();
          if (parallelTemperingPressures.empty())
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'ExternalPressures' must contain at least one pressure\n"));
          }
          // a zero pressure has ln(beta f) = -infinity, which the reweighting can not hold (-ffast-math)
          if (std::ranges::any_of(parallelTemperingPressures, [](double P) { return !(P > 0.0); }))
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'ExternalPressures' must all be positive [Pa]\n"));
          }
          if (std::ranges::adjacent_find(parallelTemperingPressures, std::greater_equal<double>{}) !=
              parallelTemperingPressures.end())
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'ExternalPressures' must be sorted in strictly increasing order "
                            "(swaps are attempted between neighboring pressures)\n"));
          }
        }
        else
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ExternalPressures' must be a sorted list of pressures or the string "
                          "'auto'\n"));
        }
      }

      if (!value.contains("ExternalTemperature") && parallelTemperingTemperatures.empty())
      {
        throw std::runtime_error(
            std::format("[Input reader]: framework must have a key 'ExternalTemperature' with a value of "
                        "floating-point-type'\n"));
      }
      double T = 300.0;
      if (value.contains("ExternalTemperature"))
      {
        T = value["ExternalTemperature"].get<double>();
      }
      else if (!parallelTemperingTemperatures.empty())
      {
        // the template system is constructed at the first ladder temperature; the driver re-pins
        // each replica to its own temperature
        T = parallelTemperingTemperatures.front();
      }

      std::optional<double> P{};
      if (value.contains("ExternalPressure"))
      {
        P = value["ExternalPressure"].get<double>();
        // a reservoir of negative pressure has no fugacity the swap moves can take (zero is a reservoir without
        // molecules: no insertion, every deletion)
        if (!(P.value() >= 0.0))
        {
          throw std::runtime_error(
              std::format("[Input reader]: system {}: 'ExternalPressure' must not be negative\n", systemId));
        }
      }
      else if (!parallelTemperingPressures.empty())
      {
        // the template system is constructed at the first ladder pressure; the driver re-pins each
        // replica to its own pressure (recomputing the fugacity coefficients)
        P = parallelTemperingPressures.front();
      }
      // Per-component chemical potentials: the swap acceptance uses beta*f_i = beta*phi_i*y_i*P (thermal wavelength
      // cancelled), so mu_i imposes the fugacity f_i = kT exp(mu_i/kT). The reservoir is the ideal-gas mixture of
      // these fugacities: P = sum_i f_i, y_i = f_i / P, phi_i = 1 (an equation-of-state coefficient would shift mu_i).
      const bool hasChemicalPotentials = std::ranges::any_of(
          jsonChemicalPotentials[systemId], [](const std::optional<double>& mu) { return mu.has_value(); });
      if (hasChemicalPotentials)
      {
        if (value.contains("ExternalPressure") || value.contains("ExternalPressures"))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: system {}: a component 'ChemicalPotential' sets the reservoir pressure; remove "
              "'ExternalPressure'/'ExternalPressures'\n",
              systemId));
        }
        if (simulationType == SimulationType::HyperParallelTempering ||
            simulationType == SimulationType::ReweightedHistogram || simulationType == SimulationType::ParallelTMMC)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: system {}: a component 'ChemicalPotential' cannot be used with a simulation type "
              "that converts pressures to fugacities per state point\n",
              systemId));
        }
        // (relative to the largest chemical potential, a pair-swap salt counted once: System::imposeChemicalPotentials)
        for (std::size_t i = 0; i != jsonNumberOfComponents; ++i)
        {
          if (jsonChemicalPotentials[systemId][i].has_value())
          {
            jsonComponents[systemId][i].chemicalPotential = jsonChemicalPotentials[systemId][i];
          }
        }
        const double totalFugacity = System::imposeChemicalPotentials(jsonComponents[systemId], T);
        if (!(totalFugacity > 0.0) || !isFiniteValue(totalFugacity))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: system {}: the chemical potentials give a reservoir fugacity of {} (exp(mu/kT) "
              "under- or overflows at T = {} K)\n",
              systemId, totalFugacity, T));
        }
        P = totalFugacity * Units::PressureConversionFactor;
      }

      // resolve 'LnPartitionFunction' entries given as species names at this system's temperature
      PartitionFunction::Source thermochemicalDatabase = PartitionFunction::Source::NASA;
      if (value.contains("ThermochemicalDatabase") && value["ThermochemicalDatabase"].is_string())
      {
        const std::string databaseString = value["ThermochemicalDatabase"].get<std::string>();
        if (caseInSensStringCompare(databaseString, "NASA"))
        {
          thermochemicalDatabase = PartitionFunction::Source::NASA;
        }
        else if (caseInSensStringCompare(databaseString, "JANAF"))
        {
          thermochemicalDatabase = PartitionFunction::Source::JANAF;
        }
        else
        {
          throw std::runtime_error(
              std::format("[Input reader]: system {}: unknown 'ThermochemicalDatabase' '{}'; use \"NASA\" or "
                          "\"JANAF\"\n",
                          systemId, databaseString));
        }
      }

      for (std::size_t i = 0; i != jsonNumberOfComponents; ++i)
      {
        if (jsonLnPartitionFunctionSpecies[i].has_value())
        {
          const std::string& speciesName = jsonLnPartitionFunctionSpecies[i].value();
          if (!PartitionFunction::contains(speciesName, thermochemicalDatabase))
          {
            throw std::runtime_error(
                std::format("[Input reader]: system {} component {}: no thermochemical data found for species "
                            "'{}' in the {} database; use a different species name, database, or specify "
                            "'LnPartitionFunction' as a number\n",
                            systemId, i, speciesName,
                            thermochemicalDatabase == PartitionFunction::Source::NASA ? "NASA/JANAF" : "JANAF"));
          }
          jsonComponents[systemId][i].lnPartitionFunction =
              PartitionFunction::logPartitionFunction(speciesName, T, thermochemicalDatabase);
          jsonComponents[systemId][i].lnPartitionFunctionSpecies = speciesName;
          jsonComponents[systemId][i].lnPartitionFunctionFromJANAF =
              thermochemicalDatabase == PartitionFunction::Source::JANAF;
        }
      }

      bool hasExternalField = false;
      if (value.contains("ExternalField") && value["ExternalField"].is_boolean())
      {
        hasExternalField = value["ExternalField"].get<bool>();
      }

      std::optional<SimulationBox> restart_simulation_box{};
      std::vector<std::vector<double3>> restart_velocities{};
      if (value.contains("RestartFileName") && !value["RestartFileName"].is_string())
      {
        throw std::runtime_error(std::format("[Input reader]: system {} RestartFileName must be a string", systemId));
      }
      if (value.contains("RestartFileName"))
      {
        std::filesystem::path restartFileName = value["RestartFileName"].get<std::string>();
        if (restartFileName.is_relative()) restartFileName = inputDirectory / restartFileName;
        restartFileName = restartFileName.lexically_normal();

        std::error_code restartError;
        if (!std::filesystem::is_regular_file(restartFileName, restartError))
        {
          std::filesystem::path jsonRestartFileName = restartFileName;
          jsonRestartFileName += ".json";
          restartError.clear();

          if (!std::filesystem::is_regular_file(jsonRestartFileName, restartError))
          {
            throw std::runtime_error(std::format(
                "[Input reader]: restart file '{}' not found or not a regular file{}\n", jsonRestartFileName.string(),
                restartError ? std::format(" ({})", restartError.message()) : std::string{}));
          }
          restartFileName = std::move(jsonRestartFileName);
        }

        std::ifstream input_restart_file(restartFileName);
        if (!input_restart_file)
        {
          throw std::runtime_error(
              std::format("[Input reader]: unable to open restart file '{}'", restartFileName.string()));
        }

        nlohmann::basic_json<nlohmann::raspa_map> restart_data{};

        try
        {
          restart_data = nlohmann::json::parse(input_restart_file);
        }
        catch (const nlohmann::json::parse_error& ex)
        {
          throw std::runtime_error(std::format("[Input reader]: invalid JSON in restart file '{}' at byte {}: {}",
                                               restartFileName.string(), ex.byte, ex.what()));
        }
        if (!restart_data.is_object())
        {
          throw std::runtime_error(
              std::format("[Input reader]: restart file '{}' must contain a JSON object", restartFileName.string()));
        }

        if (simulationType == SimulationType::EnergyEvaluation)
        {
          std::set<std::string, InsensitiveCompare> componentNames;
          for (const Component& component : jsonComponents[systemId])
          {
            if (!componentNames.insert(component.name).second)
            {
              throw std::runtime_error(
                  std::format("[Input reader]: system {} EnergyEvaluation cannot unambiguously read restart "
                              "coordinates because component name '{}' occurs more than once",
                              systemId, component.name));
            }
          }

          for (const auto& [restartKey, unused] : restart_data.items())
          {
            static_cast<void>(unused);
            if (!caseInSensStringCompare(restartKey, "SimulationBox") && !caseInSensStringCompare(restartKey, "Velocities") &&
                !componentNames.contains(restartKey))
            {
              throw std::runtime_error(
                  std::format("[Input reader]: system {} restart file '{}' contains unknown component key '{}'; "
                              "expected a configured component name, 'SimulationBox' or 'Velocities'",
                              systemId, restartFileName.string(), restartKey));
            }
          }
          for (const std::string& componentName : componentNames)
          {
            if (!restart_data.contains(componentName))
            {
              throw std::runtime_error(
                  std::format("[Input reader]: system {} restart file '{}' has no coordinate array for component "
                              "'{}'; use an empty array when that component has zero molecules",
                              systemId, restartFileName.string(), componentName));
            }
          }
        }

        for (std::size_t i = 0; i < jsonComponents[systemId].size(); ++i)
        {
          std::string component_name = jsonComponents[systemId][i].name;
          if (restart_data.contains(component_name))
          {
            std::vector<double3> restart_positions = restart_data[component_name].get<std::vector<double3>>();
            const std::size_t atomsPerMolecule = jsonComponents[systemId][i].atoms.size();
            if (atomsPerMolecule == 0uz || restart_positions.size() % atomsPerMolecule != 0uz)
            {
              throw std::runtime_error(
                  std::format("[Input reader]: restart file '{}' contains {} coordinates for component '{}' "
                              "with {} atoms per molecule",
                              restartFileName.string(), restart_positions.size(), component_name, atomsPerMolecule));
            }
            if (std::ranges::any_of(
                    restart_positions, [](const double3& position)
                    { return !isFiniteValue(position.x) || !isFiniteValue(position.y) || !isFiniteValue(position.z); }))
            {
              throw std::runtime_error(
                  std::format("[Input reader]: restart file '{}' contains a non-finite coordinate for component '{}'",
                              restartFileName.string(), component_name));
            }
            jsonRestartFilePositions[systemId][i] = restart_positions;
          }
        }

        if (simulationType == SimulationType::EnergyEvaluation &&
            std::ranges::any_of(jsonCreateNumberOfMolecules[systemId], [](std::size_t count) { return count != 0uz; }))
        {
          throw std::runtime_error(
              std::format("[Input reader]: system {} EnergyEvaluation with RestartFileName requires every "
                          "CreateNumberOfMolecules value to be zero; generated molecules would alter the snapshot",
                          systemId));
        }

        // the velocities of those atoms, when the file has them: molecular dynamics starts from them
        if (restart_data.contains("Velocities"))
        {
          if (!restart_data["Velocities"].is_object())
          {
            throw std::runtime_error(std::format(
                "[Input reader]: 'Velocities' in restart file '{}' must be an object with the velocities of the "
                "atoms per component\n",
                restartFileName.string()));
          }
          restart_velocities.resize(jsonComponents[systemId].size());
          for (std::size_t i = 0; i < jsonComponents[systemId].size(); ++i)
          {
            std::string component_name = jsonComponents[systemId][i].name;
            if (!restart_data["Velocities"].contains(component_name)) continue;
            restart_velocities[i] = restart_data["Velocities"][component_name].get<std::vector<double3>>();
            for (const double3& velocity : restart_velocities[i])
            {
              if (!isFiniteValue(velocity.x) || !isFiniteValue(velocity.y) || !isFiniteValue(velocity.z))
              {
                throw std::runtime_error(std::format(
                    "[Input reader]: 'Velocities' of component '{}' in the restart file holds a value that is "
                    "not finite\n", component_name));
              }
            }
            if (restart_velocities[i].size() != jsonRestartFilePositions[systemId][i].size())
            {
              throw std::runtime_error(std::format(
                  "[Input reader]: restart file '{}' has {} velocities for the {} positions of component '{}'\n",
                  restartFileName.string(), restart_velocities[i].size(), jsonRestartFilePositions[systemId][i].size(),
                  component_name));
            }
          }
        }

        if (restart_data.contains("SimulationBox"))
        {
          restart_simulation_box = restart_data["SimulationBox"].get<SimulationBox>();
        }
      }

      if (caseInSensStringCompare(typeString, "Framework"))
      {
        // Parse framework options
        if (!value.contains("Name") && !value.contains("FileName"))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: framework must have a key 'Name' and/or 'FileName' with a value of string-type\n"));
        }

        // 'FileName' locates the CIF-file (path allowed); 'Name' is the framework identity used in output
        // filenames. When only 'FileName' is given the name is derived from the file stem; when only 'Name' is
        // given the CIF-file is looked up as 'Name.cif' in the working directory or RASPA_DIR.
        std::string frameworkFileNameString{};
        std::string frameworkNameString{};
        if (value.contains("FileName"))
        {
          if (!value["FileName"].is_string())
          {
            throw std::runtime_error(
                std::format("[Input reader]: framework 'FileName' must have a value of string-type\n"));
          }
          frameworkFileNameString = value["FileName"].get<std::string>();
          frameworkNameString = deriveNameFromFileName("framework", frameworkFileNameString);
        }
        if (value.contains("Name"))
        {
          frameworkNameString = value["Name"].get<std::string>();
          checkNameIsNotAPath("framework", frameworkNameString);
          if (frameworkFileNameString.empty())
          {
            frameworkFileNameString = frameworkNameString;
          }
        }

        bool autoNumberOfUnitCells = false;
        int3 jsonNumberOfUnitCells{1, 1, 1};
        if (value.contains("NumberOfUnitCells"))
        {
          if (jsonIsAuto(value["NumberOfUnitCells"]))
          {
            autoNumberOfUnitCells = true;
          }
          else if (value["NumberOfUnitCells"].is_array())
          {
            jsonNumberOfUnitCells = parseInt3("NumberOfUnitCells", value["NumberOfUnitCells"]);
            if (jsonNumberOfUnitCells.x < 1 || jsonNumberOfUnitCells.y < 1 || jsonNumberOfUnitCells.z < 1)
            {
              throw std::runtime_error(
                  "[Input reader]: 'NumberOfUnitCells' must be at least 1 in every direction\n");
            }
          }
          else
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'NumberOfUnitCells' must be an array of 3 integers or "
                            "the string 'auto'\n"));
          }
        }

        double heliumVoidFraction{1.0};
        if (value.contains("HeliumVoidFraction"))
        {
          heliumVoidFraction = value["HeliumVoidFraction"].get<double>();
        }

        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }

        const std::string file_content = readFileContent(frameworkFileNameString, ".cif");

        if (const auto cif = CIFReader::readCIFString(file_content, forceFields[systemId].value(), useChargesFrom);
            cif.has_value())
        {
          auto [simulation_box, space_group_hall_symbol, defined_atoms, fractional_atoms_unit_cell] = cif.value();
          if (autoNumberOfUnitCells)
          {
            // Minimum supercell so that 2 * cut-off fits in each perpendicular width (MIC).
            // Uses the force-field cut-offs present at read time (defaults or system overrides).
            const ForceField& forceField = forceFields[systemId].value();
            double cutOff = std::max(
                {forceField.cutOffFrameworkVDWAutomatic ? 0.0 : forceField.cutOffFrameworkVDW,
                 forceField.cutOffMoleculeVDWAutomatic ? 0.0 : forceField.cutOffMoleculeVDW,
                 (forceField.useCharge || forceField.phastMutualPolarization) && !forceField.cutOffCoulombAutomatic
                     ? forceField.cutOffCoulomb
                     : 0.0,
                 mbxInput.minimumImageCutOff()});
            if (cutOff <= 0.0 &&
                (forceField.cutOffFrameworkVDWAutomatic || forceField.cutOffMoleculeVDWAutomatic ||
                 ((forceField.useCharge || forceField.phastMutualPolarization) && forceField.cutOffCoulombAutomatic)))
            {
              cutOff = 12.0;
            }
            jsonNumberOfUnitCells = simulation_box.smallestNumberOfUnitCellsForMinimumImagesConvention(cutOff);
            jsonNumberOfUnitCells.x = std::max(jsonNumberOfUnitCells.x, std::int32_t{1});
            jsonNumberOfUnitCells.y = std::max(jsonNumberOfUnitCells.y, std::int32_t{1});
            jsonNumberOfUnitCells.z = std::max(jsonNumberOfUnitCells.z, std::int32_t{1});
          }
          Framework framework =
              Framework(forceFields[systemId].value(), frameworkNameString, simulation_box, space_group_hall_symbol,
                        defined_atoms, fractional_atoms_unit_cell, jsonNumberOfUnitCells);

          if (value.contains("FrameworkDefinition"))
          {
            if (!value["FrameworkDefinition"].is_string())
            {
              throw std::runtime_error("[Input reader]: 'FrameworkDefinition' must have a value of string type\n");
            }
            framework.readFrameworkDefinition(forceFields[systemId].value(),
                                              value["FrameworkDefinition"].get<std::string>());
          }

          if (value.contains("FrameworkType"))
          {
            if (!value["FrameworkType"].is_string())
            {
              throw std::runtime_error("[Input reader]: 'FrameworkType' must have a value of string type\n");
            }
            const std::string frameworkType = value["FrameworkType"].get<std::string>();
            if (caseInSensStringCompare(frameworkType, "Flexible"))
            {
              // Without a definition there are no potentials to move on: the atoms had no real-space interaction with
              // each other at all, next to an Ewald sum that did count them.
              if (!value.contains("FrameworkDefinition"))
              {
                throw std::runtime_error(
                    "[Input reader]: 'FrameworkType' 'Flexible' requires a 'FrameworkDefinition' with the potentials "
                    "of the framework\n");
              }
              framework.setRigid(forceFields[systemId].value(), false);
            }
            else if (caseInSensStringCompare(frameworkType, "Rigid"))
            {
              if (framework.isMixed())
              {
                throw std::runtime_error(
                    "[Input reader]: 'FrameworkType' 'Rigid' cannot override a framework definition that uses "
                    "'Groups'\n");
              }
              if (value.contains("FrameworkDefinition")) framework.setRigid(forceFields[systemId].value(), true);
            }
            else
            {
              throw std::runtime_error(std::format(
                  "[Input reader]: unknown 'FrameworkType' '{}'; expected 'Rigid' or 'Flexible'\n", frameworkType));
            }
          }

          if (simulationType == SimulationType::EnergyEvaluation && restart_simulation_box.has_value())
          {
            throw std::runtime_error(
                std::format("[Input reader]: system {} EnergyEvaluation cannot apply 'SimulationBox' from a "
                            "coordinate restart to a Framework system because the JSON snapshot does not store "
                            "framework coordinates; omit that field and use the matching CIF/unit-cell definition",
                            systemId));
          }

          // create system
          systems[systemId] =
              System(forceFields[systemId].value(), std::nullopt, hasExternalField, T, P, heliumVoidFraction,
                     std::move(framework), jsonComponents[systemId], jsonRestartFilePositions[systemId],
                     jsonCreateNumberOfMolecules[systemId], jsonNumberOfBlocks, mc_moves_probabilities, writeEnergyLog,
                     computeZeroLoadingHeatOfAdsorption, mbxInput);
        }
        // refused like every other input error (an exit ended the Python interpreter that read the input)
        else if (cif.error() == CIFReader::ParseError::invalidInput)
        {
          throw std::runtime_error(
              std::format("[Input reader]: the CIF file of framework '{}' is not valid input\n", frameworkNameString));
        }
        else if (cif.error() == CIFReader::ParseError::invalidForceField)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: not all atoms of the CIF file of framework '{}' are defined in the force field\n",
              frameworkNameString));
        }
        else if (cif.error() == CIFReader::ParseError::partialOccupancy)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: the CIF file of framework '{}' has sites with an occupancy below one (a disordered "
              "structure). The alternatives would all be loaded as whole atoms; keep the sites of one of them in "
              "the file, at an occupancy of one\n",
              frameworkNameString));
        }
      }
      else if (caseInSensStringCompare(typeString, "Box"))
      {
        // Parse box options
        double3 boxLengths{25.0, 25.0, 25.0};
        if (value.contains("BoxLengths"))
        {
          boxLengths = parseDouble3("BoxLengths", value["BoxLengths"]);
        }

        double3 boxAngles{90.0, 90.0, 90.0};
        if (value.contains("BoxAngles"))
        {
          boxAngles = parseDouble3("BoxAngles", value["BoxAngles"]);
        }
        // lengths and angles that make a cell: the cell matrix had a NaN in it otherwise, or no volume (and the
        // perpendicular widths, the cut-offs and the wave vectors of the Ewald sum with it)
        for (double length : {boxLengths.x, boxLengths.y, boxLengths.z})
        {
          if (!isFiniteValue(length) || !(length > 0.0))
            throw std::runtime_error("[Input reader]: 'BoxLengths' must be positive and finite\n");
        }
        for (double angle : {boxAngles.x, boxAngles.y, boxAngles.z})
        {
          if (!isFiniteValue(angle) || !(angle > 0.0) || !(angle < 180.0))
            throw std::runtime_error("[Input reader]: 'BoxAngles' must lie between 0 and 180 degrees\n");
        }
        boxAngles = boxAngles * (std::numbers::pi / 180.0);
        {
          const double ca = std::cos(boxAngles.x), cb = std::cos(boxAngles.y), cg = std::cos(boxAngles.z);
          if (!(1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg > 1.0e-12))
            throw std::runtime_error("[Input reader]: 'BoxAngles' do not make a cell (no volume)\n");
        }

        if (!forceFields[systemId].has_value())
        {
          throw std::runtime_error(std::format("[Input reader]: No forcefield specified or found'\n"));
        }
        SimulationBox simulationBox{boxLengths.x, boxLengths.y, boxLengths.z, boxAngles.x, boxAngles.y, boxAngles.z};

        if (restart_simulation_box.has_value())
        {
          simulationBox = restart_simulation_box.value();
        }

        systems[systemId] = System(forceFields[systemId].value(), simulationBox, hasExternalField, T, P, 1.0, {},
                                   jsonComponents[systemId], jsonRestartFilePositions[systemId],
                                   jsonCreateNumberOfMolecules[systemId], jsonNumberOfBlocks, mc_moves_probabilities,
                                   writeEnergyLog, computeZeroLoadingHeatOfAdsorption, mbxInput);
      }
      else
      {
        throw std::runtime_error(
            std::format("[Input reader]: system key 'Type' must have value 'Box' or 'Framework'\n"));
      }
      systems[systemId].initialVelocities = std::move(restart_velocities);
      systems[systemId].energyBiasSettings = parsedEnergyBias;
      systems[systemId].energyBiasInputSpecified = energyBiasSpecified;
      if (systems[systemId].hasCustomEnergyBiasConfig() && simulationType == SimulationType::Minimization)
      {
        throw std::invalid_argument("[Input reader]: Energy-bias insertion options cannot be used with Minimization");
      }
      mbxInput.configure(value, systems[systemId], mbxRun, hasExternalField, useChargesFrom);

      // the system renormalizes the mole fractions over its swappable components (and copies a pair driver's to
      // its partner), so the imposed fugacities survive only when every such component has a chemical potential
      // (both ions of a pair-swap salt are at the mean of their chemical potentials: the moves take the product)
      const std::vector<std::optional<double>> imposedLogFugacity =
          hasChemicalPotentials
              ? System::imposedLogFugacities(systems[systemId].components, systems[systemId].beta)
              : std::vector<std::optional<double>>{};
      for (std::size_t i = 0; hasChemicalPotentials && i != jsonNumberOfComponents; ++i)
      {
        if (!jsonChemicalPotentials[systemId][i].has_value()) continue;
        const Component& component = systems[systemId].components[i];
        const double betaFugacity = systems[systemId].beta * component.fugacityCoefficient.value_or(1.0) *
                                    component.molFraction * systems[systemId].pressure;
        const double betaMu = imposedLogFugacity[i].value_or(systems[systemId].beta *
                                                             jsonChemicalPotentials[systemId][i].value());
        if (!(std::abs(std::log(betaFugacity) - betaMu) <= 1e-8 * std::max(1.0, std::abs(betaMu))))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: system {}: once a component has a 'ChemicalPotential', every swappable component "
              "needs one (component {} would not be at its imposed chemical potential)\n",
              systemId, i));
        }
      }

      {
        if (value.contains("CellType"))
        {
          if (!value["CellType"].is_string())
          {
            throw std::runtime_error("[Input reader]: 'CellType' must have a value of string type\n");
          }
          const std::string cellType = value["CellType"].get<std::string>();
          const std::optional<CellMinimizationType> parsedCellType = cellMinimizationTypeFromString(cellType);
          if (!parsedCellType.has_value())
          {
            throw std::runtime_error(
                std::format("[Input reader]: unknown 'CellType' '{}'; expected 'Fixed', 'Isotropic', 'Anisotropic', "
                            "'Monoclinic', 'Regular', 'RegularUpperTriangle', or 'MonoclinicUpperTriangle'\n",
                            cellType));
          }
          systems[systemId].cellMinimizationType = parsedCellType.value();
        }
        if (value.contains("MonoclinicAngleType"))
        {
          if (!value["MonoclinicAngleType"].is_string())
          {
            throw std::runtime_error("[Input reader]: 'MonoclinicAngleType' must have a value of string type\n");
          }
          const std::string angleType = value["MonoclinicAngleType"].get<std::string>();
          const std::optional<MonoclinicAngleType> parsedAngleType = monoclinicAngleTypeFromString(angleType);
          if (!parsedAngleType.has_value())
          {
            throw std::runtime_error(std::format(
                "[Input reader]: unknown 'MonoclinicAngleType' '{}'; expected 'Alpha', 'Beta', or 'Gamma'\n",
                angleType));
          }
          systems[systemId].monoclinicAngleType = parsedAngleType.value();
        }

        double3 inputPressureDiagonal(systems[systemId].input_pressure, systems[systemId].input_pressure,
                                      systems[systemId].input_pressure);
        if (value.contains("ExternalPressureX") && value["ExternalPressureX"].is_number())
        {
          inputPressureDiagonal.x = value["ExternalPressureX"].get<double>();
        }
        if (value.contains("ExternalPressureY") && value["ExternalPressureY"].is_number())
        {
          inputPressureDiagonal.y = value["ExternalPressureY"].get<double>();
        }
        if (value.contains("ExternalPressureZ") && value["ExternalPressureZ"].is_number())
        {
          inputPressureDiagonal.z = value["ExternalPressureZ"].get<double>();
        }
        systems[systemId].input_pressureTensorDiagonal = inputPressureDiagonal;
        systems[systemId].pressureTensorDiagonal = inputPressureDiagonal / Units::PressureConversionFactor;
        // Three equal entries are a hydrostatic pressure, for which the volume moves (and the exchange of boxes)
        // take the scalar pressure of the system: it has to be that entry. Given by 'ExternalPressureX/Y/Z' alone it
        // was left at its default, and the work jumped from the tensor to that scalar where the entries met.
        if ((value.contains("ExternalPressureX") || value.contains("ExternalPressureY") ||
             value.contains("ExternalPressureZ")) &&
            inputPressureDiagonal.x == inputPressureDiagonal.y && inputPressureDiagonal.y == inputPressureDiagonal.z &&
            inputPressureDiagonal.x != systems[systemId].input_pressure)
        {
          if ((value.contains("ExternalPressure") && value["ExternalPressure"].is_number()) || hasChemicalPotentials)
          {
            throw std::runtime_error(std::format(
                "[Input reader]: system {}: 'ExternalPressureX/Y/Z' are one hydrostatic pressure ({}) that differs "
                "from the pressure of the system ({}, 'ExternalPressure' or the reservoir of the chemical "
                "potentials); give one of the two\n",
                systemId, inputPressureDiagonal.x, systems[systemId].input_pressure));
          }
          systems[systemId].input_pressure = inputPressureDiagonal.x;
          systems[systemId].pressure = inputPressureDiagonal.x / Units::PressureConversionFactor;
          // The equation of state of the system was made at its construction, where this pressure was not known
          // yet (zero): the swap moves then ran with a fugacity coefficient of one, and the excess loading and the
          // density of the bulk fluid were those of an empty reservoir. It is made again at the pressure, as
          // 'ExternalPressure' has it; a reservoir of negative pressure is refused as it is there.
          const bool hasSwappableComponent = std::ranges::any_of(
              systems[systemId].components, [](const Component& component) { return component.swappable; });
          if (hasSwappableComponent && !(inputPressureDiagonal.x >= 0.0))
          {
            throw std::runtime_error(std::format(
                "[Input reader]: system {}: the hydrostatic pressure of 'ExternalPressureX/Y/Z' must not be negative "
                "with components that are exchanged with a reservoir\n",
                systemId));
          }
          if (inputPressureDiagonal.x >= 0.0)
          {
            for (Component& component : systems[systemId].components)
            {
              if (!component.fugacityCoefficientGiven) component.fugacityCoefficient = std::nullopt;
            }
            systems[systemId].equationOfState = EquationOfState(
                EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals,
                systems[systemId].temperature, systems[systemId].input_pressure, systems[systemId].simulationBox,
                systems[systemId].heliumVoidFraction, systems[systemId].components);
          }
        }
        if (systems[systemId].cellMinimizationType != CellMinimizationType::Fixed &&
            (value.contains("ExternalPressureX") || value.contains("ExternalPressureY") ||
             value.contains("ExternalPressureZ")))
        {
          throw std::runtime_error(
              "[Input reader]: variable-cell minimization supports hydrostatic 'ExternalPressure' only");
        }
      }

      // (a value of another type was skipped, and the key being there then kept the transition-matrix driver from
      // switching the bias on: "MacroStateUseBias": 1 ran unbiased without a word)
      if (value.contains("MacroStateUseBias"))
      {
        if (!value["MacroStateUseBias"].is_boolean())
        {
          throw std::runtime_error("[Input reader]: 'MacroStateUseBias' must be a boolean\n");
        }
        systems[systemId].tmmc.useBias = value["MacroStateUseBias"].get<bool>();
      }
      // Wang-Landau exploration before production, and a fresh start of the statistics and the bias after
      // initialization: both were switches of the transition matrix that no keyword reached
      for (const auto& [keyword, flag] :
           {std::pair{"MacroStateUseWangLandau", &systems[systemId].tmmc.useWangLandau},
            std::pair{"MacroStateRezeroAfterInitialization", &systems[systemId].tmmc.rezeroAfterInitialization}})
      {
        if (!value.contains(keyword)) continue;
        if (!value[keyword].is_boolean())
        {
          throw std::runtime_error(std::format("[Input reader]: '{}' must be a boolean\n", keyword));
        }
        *flag = value[keyword].get<bool>();
      }

      if (value.contains("MacroStateMinimumNumberOfMolecules"))
      {
        // (a negative number, 5.0 or a string was skipped, and the range started at zero)
        if (!value["MacroStateMinimumNumberOfMolecules"].is_number_unsigned())
        {
          throw std::runtime_error(
              "[Input reader]: 'MacroStateMinimumNumberOfMolecules' must be an unsigned integer\n");
        }
        systems[systemId].tmmc.minMacrostate = value["MacroStateMinimumNumberOfMolecules"].get<std::size_t>();
      }

      if (value.contains("MacroStateMaximumNumberOfMolecules"))
      {
        if (jsonIsAuto(value["MacroStateMaximumNumberOfMolecules"]))
        {
          if (!computeBET)
          {
            throw std::runtime_error(
                std::format("[Input reader]: 'MacroStateMaximumNumberOfMolecules': 'auto' scouts occupancy at "
                            "nitrogen P0; it is only valid with 'ComputeBET': true\n"));
          }
          autoMacroStateMaximum = true;
        }
        else if (value["MacroStateMaximumNumberOfMolecules"].is_number_unsigned())
        {
          systems[systemId].tmmc.maxMacrostate = value["MacroStateMaximumNumberOfMolecules"].get<std::size_t>();
        }
        else
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'MacroStateMaximumNumberOfMolecules' must be an unsigned integer or "
                          "the string 'auto'\n"));
        }
      }

      systems[systemId].reactions.list = std::move(jsonReactions[systemId]);
      // the stoichiometries index every component: check their length before the fractional molecules use them
      for (std::size_t reactionId = 0uz; const Reaction& reaction : systems[systemId].reactions.list)
      {
        if (reaction.reactantStoichiometry.size() != systems[systemId].numerOfAdsorbateComponents() ||
            reaction.productStoichiometry.size() != systems[systemId].numerOfAdsorbateComponents())
        {
          throw std::runtime_error(
              std::format("[Input reader]: reaction {} of system {} has a mismatched stoichiometry ({} given, not "
                          "equal to twice the number of components {})\n",
                          reactionId, systemId,
                          reaction.productStoichiometry.size() + reaction.reactantStoichiometry.size(),
                          2uz * systems[systemId].numerOfAdsorbateComponents()));
        }
        ++reactionId;
      }
      if (!systems[systemId].reactions.list.empty() && systems[systemId].usesReactionConventionalCFCMC())
      {
        systems[systemId].createReactionFractionalMolecules();
      }

      readCrossLinks(value, systems[systemId]);
      validateElectrostatics(systems[systemId], simulationType, value.contains("Polymerization"));
      // The driver has one set of reaction settings for all its systems. Every block was read into that one set:
      // the settings of a later system replaced those of the earlier ones for the keys it gave, and what it left out
      // kept the value of the earlier system instead of the default. Each block is read on its own, and a system
      // that asks for other settings than the first is refused.
      if (value.contains("Polymerization"))
      {
        PolymerizationSettings systemSettings{};
        readPolymerization(value, systems[systemId], systemSettings);
        if (polymerizationSettingsSystem.has_value() && !(systemSettings == polymerizationSettings))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: the 'Polymerization' settings of system {} differ from those of system {} "
              "('ScanEvery', 'StartCycle', 'TargetConversion', 'RelaxationSteps', 'MaximumReactionsPerScan', the "
              "output switches, 'TemplateFile' and 'Tacticity' hold for all systems of a run; the 'Reactions' and "
              "the bonded tables may differ)\n",
              systemId, *polymerizationSettingsSystem));
        }
        if (!polymerizationSettingsSystem.has_value())
        {
          polymerizationSettings = systemSettings;
          polymerizationSettingsSystem = systemId;
        }
      }

      if (value.contains("ComputeEnergyHistogram") && value["ComputeEnergyHistogram"].is_boolean())
      {
        if (value["ComputeEnergyHistogram"].get<bool>())
        {
          std::size_t sampleEnergyHistogramEvery{1};
          if (value.contains("SampleEnergyHistogramEvery") && value["SampleEnergyHistogramEvery"].is_number_unsigned())
          {
            sampleEnergyHistogramEvery = value["SampleEnergyHistogramEvery"].get<std::size_t>();
          }

          std::size_t writeEnergyHistogramEvery{5000};
          if (value.contains("WriteEnergyHistogramEvery") && value["WriteEnergyHistogramEvery"].is_number_unsigned())
          {
            writeEnergyHistogramEvery = value["WriteEnergyHistogramEvery"].get<std::size_t>();
          }

          std::size_t numberOfBinsEnergyHistogram{128};
          if (value.contains("NumberOfBinsEnergyHistogram") &&
              value["NumberOfBinsEnergyHistogram"].is_number_unsigned())
          {
            numberOfBinsEnergyHistogram = value["NumberOfBinsEnergyHistogram"].get<std::size_t>();
          }

          double lowerLimitEnergyHistogram{-5000.0};
          if (value.contains("LowerLimitEnergyHistogram") && value["LowerLimitEnergyHistogram"].is_number())
          {
            lowerLimitEnergyHistogram = value["LowerLimitEnergyHistogram"].get<double>();
          }

          double upperLimitEnergyHistogram{1000.0};
          if (value.contains("UpperLimitEnergyHistogram") && value["UpperLimitEnergyHistogram"].is_number())
          {
            upperLimitEnergyHistogram = value["UpperLimitEnergyHistogram"].get<double>();
          }

          systems[systemId].averageEnergyHistogram = PropertyEnergyHistogram(
              jsonNumberOfBlocks, numberOfBinsEnergyHistogram, {lowerLimitEnergyHistogram, upperLimitEnergyHistogram},
              sampleEnergyHistogramEvery, writeEnergyHistogramEvery);
        }
      }

      if (value.contains("ComputeNumberOfMoleculesHistogram") &&
          value["ComputeNumberOfMoleculesHistogram"].is_boolean())
      {
        if (value["ComputeNumberOfMoleculesHistogram"].get<bool>())
        {
          std::size_t sampleNumberOfMoleculesHistogramEvery{1};
          if (value.contains("SampleNumberOfMoleculesHistogramEvery") &&
              value["SampleNumberOfMoleculesHistogramEvery"].is_number_unsigned())
          {
            sampleNumberOfMoleculesHistogramEvery = value["SampleNumberOfMoleculesHistogramEvery"].get<std::size_t>();
          }

          std::size_t writeNumberOfMoleculesHistogramEvery{5000};
          if (value.contains("WriteNumberOfMoleculesHistogramEvery") &&
              value["WriteNumberOfMoleculesHistogramEvery"].is_number_unsigned())
          {
            writeNumberOfMoleculesHistogramEvery = value["WriteNumberOfMoleculesHistogramEvery"].get<std::size_t>();
          }

          std::size_t minimumRangeNumberOfMoleculesHistogram{0};
          if (value.contains("LowerLimitNumberOfMoleculesHistogram") &&
              value["LowerLimitNumberOfMoleculesHistogram"].is_number_unsigned())
          {
            minimumRangeNumberOfMoleculesHistogram = value["LowerLimitNumberOfMoleculesHistogram"].get<std::size_t>();
          }

          std::size_t maximumRangeNumberOfMoleculesHistogram{200};
          if (value.contains("UpperLimitNumberOfMoleculesHistogram") &&
              value["UpperLimitNumberOfMoleculesHistogram"].is_number_unsigned())
          {
            maximumRangeNumberOfMoleculesHistogram = value["UpperLimitNumberOfMoleculesHistogram"].get<std::size_t>();
          }

          systems[systemId].averageNumberOfMoleculesHistogram = PropertyNumberOfMoleculesHistogram(
              jsonNumberOfBlocks, systems[systemId].components.size(),
              {minimumRangeNumberOfMoleculesHistogram, maximumRangeNumberOfMoleculesHistogram},
              sampleNumberOfMoleculesHistogramEvery, writeNumberOfMoleculesHistogramEvery);
        }
      }

      if (value.contains("ComputeNumberOfMoleculesEvolution") &&
          value["ComputeNumberOfMoleculesEvolution"].is_boolean())
      {
        if (value["ComputeNumberOfMoleculesEvolution"].get<bool>())
        {
          std::size_t sample_number_of_molecules_every{1};
          if (value.contains("SampleNumberOfMoleculesEvolutionEvery") &&
              value["SampleNumberOfMoleculesEvolutionEvery"].is_number_unsigned())
          {
            sample_number_of_molecules_every = value["SampleNumberOfMoleculesEvolutionEvery"].get<std::size_t>();
          }

          std::size_t write_number_of_molecules_evolution_every{5000};
          if (value.contains("WriteNumberOfMoleculesEvolutionEvery") &&
              value["WriteNumberOfMoleculesEvolutionEvery"].is_number_unsigned())
          {
            write_number_of_molecules_evolution_every =
                value["WriteNumberOfMoleculesEvolutionEvery"].get<std::size_t>();
          }

          // (every stage: the pre-initialization cycles advance the absolute cycle too, and the samples of the end of
          // the production fell past the capacity)
          systems[systemId].propertyNumberOfMoleculesEvolution =
              PropertyNumberOfMoleculesEvolution(numberOfPreInitializationCycles + numberOfProductionCycles +
                                                     numberOfInitializationCycles + numberOfEquilibrationCycles,
                                                 systems[systemId].components.size(), sample_number_of_molecules_every,
                                                 write_number_of_molecules_evolution_every);
        }
      }

      if (value.contains("ComputeVolumeEvolution") && value["ComputeVolumeEvolution"].is_boolean())
      {
        if (value["ComputeVolumeEvolution"].get<bool>())
        {
          std::size_t sample_volume_evolution_every{1};
          if (value.contains("SampleVolumeEvolutionEvery") && value["SampleVolumeEvolutionEvery"].is_number_unsigned())
          {
            sample_volume_evolution_every = value["SampleVolumeEvolutionEvery"].get<std::size_t>();
          }

          std::size_t write_volume_evolution_every{5000};
          if (value.contains("WriteVolumeEvolutionEvery") && value["WriteVolumeEvolutionEvery"].is_number_unsigned())
          {
            write_volume_evolution_every = value["WriteVolumeEvolutionEvery"].get<std::size_t>();
          }

          systems[systemId].propertyVolumeEvolution =
              PropertyVolumeEvolution(numberOfPreInitializationCycles + numberOfProductionCycles +
                                          numberOfInitializationCycles + numberOfEquilibrationCycles,
                                      sample_volume_evolution_every, write_volume_evolution_every);
        }
      }

      if (value.contains("ComputeRDF") && value["ComputeRDF"].is_boolean())
      {
        if (value["ComputeRDF"].get<bool>())
        {
          std::size_t sampleRDFEvery{10};
          if (value.contains("SampleRDFEvery") && value["SampleRDFEvery"].is_number_unsigned())
          {
            sampleRDFEvery = value["SampleRDFEvery"].get<std::size_t>();
          }

          std::size_t writeRDFEvery{5000};
          if (value.contains("WriteRDFEvery") && value["WriteRDFEvery"].is_number_unsigned())
          {
            writeRDFEvery = value["WriteRDFEvery"].get<std::size_t>();
          }

          std::size_t numberOfBinsRDF{128};
          if (value.contains("NumberOfBinsRDF") && value["NumberOfBinsRDF"].is_number_unsigned())
          {
            numberOfBinsRDF = value["NumberOfBinsRDF"].get<std::size_t>();
          }

          double rangeRDF{15.0};
          if (value.contains("UpperLimitRDF") && value["UpperLimitRDF"].is_number())
          {
            rangeRDF = value["UpperLimitRDF"].get<double>();
          }

          systems[systemId].propertyRadialDistributionFunction =
              PropertyRadialDistributionFunction(jsonNumberOfBlocks, systems[systemId].forceField.pseudoAtoms.size(),
                                                 numberOfBinsRDF, rangeRDF, sampleRDFEvery, writeRDFEvery);
        }
      }

      if (value.contains("ComputeConventionalRDF") && value["ComputeConventionalRDF"].is_boolean())
      {
        if (value["ComputeConventionalRDF"].get<bool>())
        {
          std::size_t sampleConventionalRDFEvery{10};
          if (value.contains("SampleConventionalRDFEvery") && value["SampleConventionalRDFEvery"].is_number_unsigned())
          {
            sampleConventionalRDFEvery = value["SampleConventionalRDFEvery"].get<std::size_t>();
          }

          std::size_t writeConventionalRDFEvery{5000};
          if (value.contains("WriteConventionalRDFEvery") && value["WriteConventionalRDFEvery"].is_number_unsigned())
          {
            writeConventionalRDFEvery = value["WriteConventionalRDFEvery"].get<std::size_t>();
          }

          std::size_t numberOfBinsConventionalRDF{128};
          if (value.contains("NumberOfBinsConventionalRDF") &&
              value["NumberOfBinsConventionalRDF"].is_number_unsigned())
          {
            numberOfBinsConventionalRDF = value["NumberOfBinsConventionalRDF"].get<std::size_t>();
          }

          double rangeConventionalRDF{15.0};
          if (value.contains("RangeConventionalRDF") && value["RangeConventionalRDF"].is_number())
          {
            rangeConventionalRDF = value["RangeConventionalRDF"].get<double>();
          }

          systems[systemId].propertyConventionalRadialDistributionFunction =
              PropertyConventionalRadialDistributionFunction(
                  jsonNumberOfBlocks, systems[systemId].forceField.pseudoAtoms.size(), numberOfBinsConventionalRDF,
                  rangeConventionalRDF, sampleConventionalRDFEvery, writeConventionalRDFEvery);
        }
      }

      // parse the time step before it is captured by the MSD/VACF properties and the thermostat below
      if (value.contains("TimeStep") && value["TimeStep"].is_number())
      {
        systems[systemId].timeStep = value["TimeStep"].get<double>();
        // (a time step of zero or less integrates nothing, and the numbers of steps the drivers derive from it,
        // times divided by the time step, are then negative or without bound)
        if (!isFiniteValue(systems[systemId].timeStep) || !(systems[systemId].timeStep > 0.0))
        {
          throw std::runtime_error(std::format(
              "[Input reader]: system {}: 'TimeStep' ({}) must be positive and finite\n", systemId,
              systems[systemId].timeStep));
        }
      }

      // dynamically corrected transition state theory: the 'dcTST' object of the system block, shared by the
      // transmission driver ('DynamicallyCorrectedTST') and the free-energy driver
      // ('DynamicallyCorrectedTSTFreeEnergy'); the geometry keys are common, the stage keys per driver
      if (value.contains("dcTST"))
      {
        const bool transmissionDriver = simulationType == SimulationType::DynamicallyCorrectedTST;
        const bool freeEnergyDriver = simulationType == SimulationType::DynamicallyCorrectedTSTFreeEnergy;
        if (!transmissionDriver && !freeEnergyDriver)
        {
          throw std::runtime_error(
              "[Input reader]: the 'dcTST' block requires 'SimulationType': 'DynamicallyCorrectedTST' or "
              "'DynamicallyCorrectedTSTFreeEnergy'\n");
        }
        if (!value["dcTST"].is_object())
        {
          throw std::runtime_error("[Input reader]: 'dcTST' must be an object\n");
        }
        const auto &block = value["dcTST"];
        static const std::set<std::string, InsensitiveCompare> geometryOptions = {
            "TaggedComponent", "BarrierPosition", "BarrierNormal", "LatticeDistance", "CageCenter", "CagesPerUnitCell",
            "CageOccupancies", "NumberOfReplicas"};
        static const std::set<std::string, InsensitiveCompare> transmissionOptions = {
            "NumberOfTransmissionCycles",    "NumberOfConstrainedEquilibrationCycles",
            "TrajectoryTime",                "LaunchTrajectoryEvery",
            "TrajectoriesPerConfiguration",  "SampleTrajectoryEvery",
            "MaximumCollectiveShell",        "PlateauWindow",
            "MaximumTranslationInPlane",     "ReinsertionInPlaneProbability",
            "TrajectoryThermostat",          "WritePairRecords",
            "SnapshotInterval",
            "BathRate",                      "CommitDistance",
            "TrajectoryTermination",         "TerminationEvents",
            "FreeEnergyInput",               "BarrierProbability",
            "BarrierProbabilityError",       "HandoverTimes",
            "OccupancyRateInputs"};
        static const std::set<std::string, InsensitiveCompare> freeEnergyOptions = {
            "NumberOfPilotCycles",      "NumberOfWindowCycles",   "NumberOfWindowEquilibrationCycles",
            "SampleEvery",              "NumberOfWindows",        "WindowSpacing",
            "WindowRange",              "WindowCenters",          "WindowStiffness",
            "FlatteningBias",           "MirrorSymmetry",         "FineBinWidth",
            "NumberOfFreeEnergyBins",   "BarrierFitRange",        "WhamTolerance",
            "WhamMaximumIterations",    "WriteWindowHistograms",  "MaximumTranslationTagged",
            "ReinsertionTaggedProbability", "TaggedMoveFraction"};
        for (auto &[optionKey, optionItem] : block.items())
        {
          if (geometryOptions.contains(optionKey)) continue;
          if (transmissionDriver && transmissionOptions.contains(optionKey)) continue;
          if (freeEnergyDriver && freeEnergyOptions.contains(optionKey)) continue;
          if (transmissionOptions.contains(optionKey) || freeEnergyOptions.contains(optionKey))
          {
            throw std::runtime_error(std::format(
                "[Input reader]: 'dcTST' option '{}' belongs to the {} driver ('SimulationType': '{}')\n", optionKey,
                freeEnergyDriver ? "transmission" : "free-energy",
                freeEnergyDriver ? "DynamicallyCorrectedTST" : "DynamicallyCorrectedTSTFreeEnergy"));
          }
          // (it was read and used by nothing: a run that asked for the diagnostics gave none, and said nothing of it)
          if (caseInSensStringCompare(optionKey, "WriteTrajectoryDiagnostics"))
          {
            throw std::runtime_error(
                "[Input reader]: the 'dcTST' option 'WriteTrajectoryDiagnostics' does not exist: the energy drift, the "
                "crossings and the end of every trajectory are written by 'WritePairRecords', which is on by default\n");
          }
          throw std::runtime_error(std::format("[Input reader]: unknown 'dcTST' option '{}'\n", optionKey));
        }

        auto readDouble3 = [&](const char *key, double3 &target)
        {
          if (block.contains(key))
          {
            if (!block[key].is_array() || block[key].size() != 3)
            {
              throw std::runtime_error(std::format("[Input reader]: 'dcTST' '{}' must be an array of 3 numbers\n", key));
            }
            target = double3(block[key][0].get<double>(), block[key][1].get<double>(), block[key][2].get<double>());
          }
        };
        auto readUnsigned = [&](const char *key, std::size_t &target)
        {
          if (block.contains(key))
          {
            if (!block[key].is_number_unsigned())
            {
              throw std::runtime_error(std::format("[Input reader]: 'dcTST' '{}' must be an unsigned integer\n", key));
            }
            target = block[key].get<std::size_t>();
          }
        };
        auto readNumber = [&](const char *key, double &target)
        {
          if (block.contains(key))
          {
            if (!block[key].is_number())
            {
              throw std::runtime_error(std::format("[Input reader]: 'dcTST' '{}' must be a number\n", key));
            }
            target = block[key].get<double>();
          }
        };
        auto readBoolean = [&](const char *key, bool &target)
        {
          if (block.contains(key))
          {
            if (!block[key].is_boolean())
            {
              throw std::runtime_error(std::format("[Input reader]: 'dcTST' '{}' must be a boolean\n", key));
            }
            target = block[key].get<bool>();
          }
        };

        // --- geometry, into either settings struct -------------------------------------------------
        auto readGeometry = [&](auto &s)
        {
          if (!block.contains("TaggedComponent") || !block["TaggedComponent"].is_string())
          {
            throw std::runtime_error("[Input reader]: 'dcTST' requires 'TaggedComponent' (the name of a component)\n");
          }
          s.taggedComponentName = block["TaggedComponent"].get<std::string>();
          std::optional<std::size_t> taggedIndex;
          for (std::size_t i = 0; i < systems[systemId].components.size(); ++i)
          {
            if (caseInSensStringCompare(systems[systemId].components[i].name, s.taggedComponentName))
            {
              taggedIndex = i;
            }
          }
          if (!taggedIndex.has_value())
          {
            throw std::runtime_error(std::format("[Input reader]: 'dcTST' 'TaggedComponent' '{}' is not a component\n",
                                                 s.taggedComponentName));
          }
          s.taggedComponent = taggedIndex.value();

          readDouble3("BarrierPosition", s.barrierPosition);
          readDouble3("BarrierNormal", s.barrierNormal);
          if (block.contains("CageCenter"))
          {
            double3 center{};
            readDouble3("CageCenter", center);
            s.cageCenter = center;
          }
          if (block.contains("CagesPerUnitCell"))
          {
            const auto &cages = block["CagesPerUnitCell"];
            if (!cages.is_array() || cages.size() != 3 || !cages[0].is_number_unsigned() ||
                !cages[1].is_number_unsigned() || !cages[2].is_number_unsigned() || cages[0].get<int>() < 1 ||
                cages[1].get<int>() < 1 || cages[2].get<int>() < 1)
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'CagesPerUnitCell' must be an array of three positive integers (the "
                  "number of cages per framework unit cell along each of its axes)\n");
            }
            s.cagesPerUnitCell = int3(cages[0].get<int>(), cages[1].get<int>(), cages[2].get<int>());
          }
          if (s.barrierNormal.length() <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'BarrierNormal' must be a non-zero vector\n");
          }
          if (!block.contains("LatticeDistance") || !block["LatticeDistance"].is_number())
          {
            throw std::runtime_error(
                "[Input reader]: 'dcTST' requires 'LatticeDistance' (the cage-to-cage distance along the normal)\n");
          }
          s.latticeDistance = block["LatticeDistance"].get<double>();
          if (s.latticeDistance <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'LatticeDistance' must be positive\n");
          }
          if (block.contains("CageOccupancies"))
          {
            const auto &occupancies = block["CageOccupancies"];
            if (!occupancies.is_array() || occupancies.size() != 2 || !occupancies[0].is_number_unsigned() ||
                !occupancies[1].is_number_unsigned())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'CageOccupancies' must be an array [n_A, n_B] of two unsigned integers "
                  "(the occupancies of cage A, including the tagged molecule, and of cage B)\n");
            }
            s.cageOccupancies = std::pair<std::size_t, std::size_t>(occupancies[0].get<std::size_t>(),
                                                                    occupancies[1].get<std::size_t>());
            if (s.cageOccupancies->first == 0)
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'CageOccupancies' n_A must be at least 1 (the tagged molecule itself is in "
                  "cage A)\n");
            }
          }
          s.numberOfReplicas = std::max<std::size_t>(1, numberOfThreads);
          readUnsigned("NumberOfReplicas", s.numberOfReplicas);
          if (s.numberOfReplicas == 0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'NumberOfReplicas' must be positive\n");
          }
        };

        if (transmissionDriver)
        {
          DcTSTSettings &s = dctstSettings;
          readGeometry(s);
          readUnsigned("NumberOfTransmissionCycles", s.numberOfTransmissionCycles);
          readUnsigned("NumberOfConstrainedEquilibrationCycles", s.numberOfConstrainedEquilibrationCycles);
          readNumber("TrajectoryTime", s.trajectoryTime);
          readUnsigned("LaunchTrajectoryEvery", s.launchTrajectoryEvery);
          readUnsigned("TrajectoriesPerConfiguration", s.trajectoriesPerConfiguration);
          readUnsigned("SampleTrajectoryEvery", s.sampleTrajectoryEvery);
          readUnsigned("MaximumCollectiveShell", s.maximumCollectiveShell);
          readNumber("MaximumTranslationInPlane", s.maximumTranslationInPlane);
          readNumber("ReinsertionInPlaneProbability", s.reinsertionInPlaneProbability);
          if (block.contains("PlateauWindow"))
          {
            if (!block["PlateauWindow"].is_array() || block["PlateauWindow"].size() != 2)
            {
              throw std::runtime_error("[Input reader]: 'dcTST' 'PlateauWindow' must be an array [begin, end] in ps\n");
            }
            s.plateauWindow = std::pair<double, double>(block["PlateauWindow"][0].get<double>(),
                                                        block["PlateauWindow"][1].get<double>());
            if (!(s.plateauWindow->first >= 0.0) || !(s.plateauWindow->second >= s.plateauWindow->first))
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'PlateauWindow' [begin, end] needs 0 <= begin <= end [ps]\n");
            }
          }
          readBoolean("WritePairRecords", s.writePairRecords);
          readNumber("SnapshotInterval", s.snapshotInterval);
          if (s.snapshotInterval < 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'SnapshotInterval' must be >= 0 [s] (0 disables)\n");
          }
          if (block.contains("TrajectoryThermostat"))
          {
            if (!block["TrajectoryThermostat"].is_string())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'TrajectoryThermostat' must be \"None\", \"Andersen\" or \"Langevin\"\n");
            }
            const std::string thermostat = block["TrajectoryThermostat"].get<std::string>();
            if (caseInSensStringCompare(thermostat, "None") || caseInSensStringCompare(thermostat, "NVE"))
            {
              s.trajectoryThermostat = DcTSTSettings::TrajectoryThermostat::None;
            }
            else if (caseInSensStringCompare(thermostat, "Andersen"))
            {
              s.trajectoryThermostat = DcTSTSettings::TrajectoryThermostat::Andersen;
            }
            else if (caseInSensStringCompare(thermostat, "Langevin"))
            {
              s.trajectoryThermostat = DcTSTSettings::TrajectoryThermostat::Langevin;
            }
            else
            {
              throw std::runtime_error(
                  std::format("[Input reader]: unknown 'dcTST' 'TrajectoryThermostat' '{}' (use \"None\", "
                              "\"Andersen\" or \"Langevin\")\n",
                              thermostat));
            }
          }
          readNumber("BathRate", s.bathRate);
          readNumber("CommitDistance", s.commitDistance);
          if (s.trajectoryThermostat != DcTSTSettings::TrajectoryThermostat::None && s.bathRate <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'BathRate' must be positive [1/ps]\n");
          }
          if (s.commitDistance < 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'CommitDistance' must be non-negative [Angstrom]\n");
          }
          if (block.contains("TrajectoryTermination"))
          {
            if (!block["TrajectoryTermination"].is_string())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'TrajectoryTermination' must be \"FixedTime\" or \"Event\"\n");
            }
            const std::string termination = block["TrajectoryTermination"].get<std::string>();
            if (caseInSensStringCompare(termination, "FixedTime"))
            {
              s.trajectoryTermination = DcTSTSettings::TrajectoryTermination::FixedTime;
            }
            else if (caseInSensStringCompare(termination, "Event"))
            {
              s.trajectoryTermination = DcTSTSettings::TrajectoryTermination::Event;
            }
            else
            {
              throw std::runtime_error(std::format(
                  "[Input reader]: unknown 'dcTST' 'TrajectoryTermination' '{}' (use \"FixedTime\" or \"Event\")\n",
                  termination));
            }
          }
          readUnsigned("TerminationEvents", s.terminationEvents);
          if (s.terminationEvents == 0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'TerminationEvents' must be at least 1\n");
          }
          if (block.contains("FreeEnergyInput"))
          {
            if (!block["FreeEnergyInput"].is_string())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'FreeEnergyInput' must be the path of the free-energy driver's JSON output\n");
            }
            s.freeEnergyInput = block["FreeEnergyInput"].get<std::string>();
          }
          if (block.contains("BarrierProbability"))
          {
            double p{0.0};
            readNumber("BarrierProbability", p);
            if (p <= 0.0)
            {
              throw std::runtime_error("[Input reader]: 'dcTST' 'BarrierProbability' must be positive [1/Angstrom]\n");
            }
            s.barrierProbability = p;
          }
          readNumber("BarrierProbabilityError", s.barrierProbabilityError);
          if (s.trajectoryTime <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'TrajectoryTime' must be positive\n");
          }
          if (block.contains("HandoverTimes"))
          {
            if (!block["HandoverTimes"].is_array())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'HandoverTimes' must be an array of times after commitment in ps\n");
            }
            s.handoverTimes.clear();
            for (const auto &item : block["HandoverTimes"])
            {
              if (!item.is_number() || item.get<double>() <= 0.0)
              {
                throw std::runtime_error("[Input reader]: 'dcTST' 'HandoverTimes' must be positive numbers [ps]\n");
              }
              s.handoverTimes.push_back(item.get<double>());
            }
            std::sort(s.handoverTimes.begin(), s.handoverTimes.end());
            s.handoverTimes.erase(std::unique(s.handoverTimes.begin(), s.handoverTimes.end()), s.handoverTimes.end());
            if (!s.handoverTimes.empty() && s.handoverTimes.back() >= s.trajectoryTime)
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'HandoverTimes' must be smaller than 'TrajectoryTime' (the cap)\n");
            }
            if (!s.handoverTimes.empty() &&
                s.trajectoryTermination != DcTSTSettings::TrajectoryTermination::Event)
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'HandoverTimes' requires 'TrajectoryTermination': \"Event\"\n");
            }
          }
          else if (s.trajectoryTermination != DcTSTSettings::TrajectoryTermination::Event)
          {
            s.handoverTimes.clear();
          }
          else
          {
            std::erase_if(s.handoverTimes, [&](double tau) { return tau >= s.trajectoryTime; });
          }
          if (block.contains("OccupancyRateInputs"))
          {
            if (!block["OccupancyRateInputs"].is_array())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'OccupancyRateInputs' must be an array of paths of the JSON outputs of "
                  "occupancy-conditioned transmission runs\n");
            }
            for (const auto &item : block["OccupancyRateInputs"])
            {
              if (!item.is_string())
              {
                throw std::runtime_error("[Input reader]: 'dcTST' 'OccupancyRateInputs' must contain strings\n");
              }
              s.occupancyRateInputs.push_back(item.get<std::string>());
            }
          }
          if (s.reinsertionInPlaneProbability < 0.0 || s.reinsertionInPlaneProbability > 1.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'ReinsertionInPlaneProbability' must be in [0, 1]\n");
          }
        }
        else
        {
          DcTSTFreeEnergySettings &s = dctstFreeEnergySettings;
          readGeometry(s);
          readUnsigned("NumberOfPilotCycles", s.numberOfPilotCycles);
          readUnsigned("NumberOfWindowCycles", s.numberOfWindowCycles);
          readUnsigned("NumberOfWindowEquilibrationCycles", s.numberOfWindowEquilibrationCycles);
          readUnsigned("SampleEvery", s.sampleEvery);
          readUnsigned("NumberOfWindows", s.numberOfWindows);
          readNumber("WindowSpacing", s.windowSpacing);
          if (block.contains("WindowRange"))
          {
            if (!block["WindowRange"].is_array() || block["WindowRange"].size() != 2)
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'WindowRange' must be an array [q_begin, q_end] in Angstrom\n");
            }
            s.windowRange = std::pair<double, double>(block["WindowRange"][0].get<double>(),
                                                      block["WindowRange"][1].get<double>());
            if (s.windowRange->second <= s.windowRange->first)
            {
              throw std::runtime_error("[Input reader]: 'dcTST' 'WindowRange' must have q_end > q_begin\n");
            }
          }
          if (block.contains("WindowCenters"))
          {
            if (!block["WindowCenters"].is_array())
            {
              throw std::runtime_error("[Input reader]: 'dcTST' 'WindowCenters' must be an array of numbers [A]\n");
            }
            for (const auto &item : block["WindowCenters"])
            {
              if (!item.is_number())
              {
                throw std::runtime_error("[Input reader]: 'dcTST' 'WindowCenters' must be an array of numbers [A]\n");
              }
              s.windowCenters.push_back(item.get<double>());
            }
            if (s.windowCenters.empty())
            {
              throw std::runtime_error(
                  "[Input reader]: 'dcTST' 'WindowCenters' is empty; give the centers [A] or leave the key out for "
                  "evenly spaced windows\n");
            }
          }
          readNumber("WindowStiffness", s.windowStiffness);
          readBoolean("FlatteningBias", s.flatteningBias);
          readBoolean("MirrorSymmetry", s.mirrorSymmetry);
          readNumber("FineBinWidth", s.fineBinWidth);
          readUnsigned("NumberOfFreeEnergyBins", s.numberOfFreeEnergyBins);
          readNumber("BarrierFitRange", s.barrierFitRange);
          readNumber("WhamTolerance", s.whamTolerance);
          readUnsigned("WhamMaximumIterations", s.whamMaximumIterations);
          readBoolean("WriteWindowHistograms", s.writeWindowHistograms);
          readNumber("MaximumTranslationTagged", s.maximumTranslationTagged);
          readNumber("ReinsertionTaggedProbability", s.reinsertionTaggedProbability);
          readNumber("TaggedMoveFraction", s.taggedMoveFraction);
          if (s.taggedMoveFraction < 0.0 || s.taggedMoveFraction > 1.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'TaggedMoveFraction' must be in [0, 1]\n");
          }
          if (s.sampleEvery == 0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'SampleEvery' must be positive\n");
          }
          if (!(s.whamTolerance > 0.0) || !(s.whamTolerance < std::numeric_limits<double>::max()))
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'WhamTolerance' must be a positive finite number\n");
          }
          if (s.whamMaximumIterations == 0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'WhamMaximumIterations' must be positive\n");
          }
          if (s.windowSpacing <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'WindowSpacing' must be positive [Angstrom]\n");
          }
          if (s.windowStiffness < 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'WindowStiffness' must be non-negative [1/Angstrom^2]\n");
          }
          if (s.fineBinWidth <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'FineBinWidth' must be positive [Angstrom]\n");
          }
          if (s.numberOfFreeEnergyBins == 0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'NumberOfFreeEnergyBins' must be positive\n");
          }
          if (s.barrierFitRange <= 0.0)
          {
            throw std::runtime_error("[Input reader]: 'dcTST' 'BarrierFitRange' must be positive [Angstrom]\n");
          }
          // (below one: the reinsertion places the tagged molecule within the support of its window only, and
          // it is the translation that brings a molecule that starts outside the support into it)
          if (s.reinsertionTaggedProbability < 0.0 || !(s.reinsertionTaggedProbability < 1.0))
          {
            throw std::runtime_error(
                "[Input reader]: 'dcTST' 'ReinsertionTaggedProbability' must be at least 0 and below 1\n");
          }
          if (s.mirrorSymmetry && s.cageOccupancies.has_value())
          {
            throw std::runtime_error(
                "[Input reader]: 'dcTST' 'MirrorSymmetry' is not available with 'CageOccupancies'\n");
          }
        }
      }

      if (value.contains("ComputeRadicalWaitingTimes") && value["ComputeRadicalWaitingTimes"].is_boolean())
      {
        if (value["ComputeRadicalWaitingTimes"].get<bool>())
        {
          if (simulationType != SimulationType::Polymerization)
          {
            throw std::runtime_error(
                "[Input reader]: 'ComputeRadicalWaitingTimes' needs 'SimulationType' : 'Polymerization'\n");
          }
          std::size_t writeEvery{5000};
          if (value.contains("WriteRadicalWaitingTimesEvery") &&
              value["WriteRadicalWaitingTimesEvery"].is_number_unsigned())
          {
            writeEvery = value["WriteRadicalWaitingTimesEvery"].get<std::size_t>();
          }
          std::size_t binsPerDecade{10};
          if (value.contains("BinsPerDecadeRadicalWaitingTimes") &&
              value["BinsPerDecadeRadicalWaitingTimes"].is_number_unsigned())
          {
            binsPerDecade = value["BinsPerDecadeRadicalWaitingTimes"].get<std::size_t>();
          }
          if (writeEvery == 0 || binsPerDecade == 0)
          {
            throw std::runtime_error(
                "[Input reader]: 'WriteRadicalWaitingTimesEvery' and 'BinsPerDecadeRadicalWaitingTimes' must be "
                "positive\n");
          }
          systems[systemId].propertyRadicalWaitingTimes = PropertyRadicalWaitingTimes(binsPerDecade, writeEvery);
        }
      }

      if (value.contains("ComputePolymerChains") && value["ComputePolymerChains"].is_boolean())
      {
        if (value["ComputePolymerChains"].get<bool>())
        {
          if (simulationType != SimulationType::Polymerization)
          {
            throw std::runtime_error("[Input reader]: 'ComputePolymerChains' needs 'SimulationType' : 'Polymerization'\n");
          }
          auto unsignedOption = [&](const std::string& name, std::size_t fallback) -> std::size_t
          {
            if (!value.contains(name)) return fallback;
            if (!value[name].is_number_unsigned())
            {
              throw std::runtime_error(std::format("[Input reader]: '{}' must be a non-negative integer\n", name));
            }
            return value[name].get<std::size_t>();
          };
          PropertyPolymerChains::Sampling sampling{PropertyPolymerChains::Sampling::Periodic};
          if (value.contains("SamplingPolymerChains"))
          {
            const std::string name = value["SamplingPolymerChains"].is_string()
                                         ? value["SamplingPolymerChains"].get<std::string>()
                                         : std::string{};
            if (caseInSensStringCompare(name, "Periodic"))
            {
              sampling = PropertyPolymerChains::Sampling::Periodic;
            }
            else if (caseInSensStringCompare(name, "BeforeReaction"))
            {
              sampling = PropertyPolymerChains::Sampling::BeforeReaction;
            }
            else
            {
              throw std::runtime_error(
                  "[Input reader]: 'SamplingPolymerChains' must be 'Periodic' or 'BeforeReaction'\n");
            }
          }
          const bool massWeighted = value.contains("MassWeightedPolymerChains") &&
                                    value["MassWeightedPolymerChains"].is_boolean() &&
                                    value["MassWeightedPolymerChains"].get<bool>();
          const std::size_t sampleChainsEvery = unsignedOption("SamplePolymerChainsEvery", 1000);
          const std::size_t writeChainsEvery = unsignedOption("WritePolymerChainsEvery", 5000);
          const std::size_t conversionBins = unsignedOption("ConversionBinsPolymerChains", 10);
          if (sampleChainsEvery == 0 || writeChainsEvery == 0 || conversionBins == 0)
          {
            throw std::runtime_error(
                "[Input reader]: 'SamplePolymerChainsEvery', 'WritePolymerChainsEvery' and "
                "'ConversionBinsPolymerChains' must be positive\n");
          }
          systems[systemId].propertyPolymerChains = PropertyPolymerChains(
              sampleChainsEvery, writeChainsEvery, sampling, unsignedOption("LagStepsPolymerChains", 0), conversionBins,
              unsignedOption("MinimumLengthPolymerChains", 2), massWeighted);
        }
      }

      if (value.contains("ComputeMSD") && value["ComputeMSD"].is_boolean())
      {
        if (value["ComputeMSD"].get<bool>())
        {
          std::size_t sampleMSDEvery{10};
          if (value.contains("SampleMSDEvery") && value["SampleMSDEvery"].is_number_unsigned())
          {
            sampleMSDEvery = value["SampleMSDEvery"].get<std::size_t>();
          }

          std::size_t writeMSDEvery{5000};
          if (value.contains("WriteMSDEvery") && value["WriteMSDEvery"].is_number_unsigned())
          {
            writeMSDEvery = value["WriteMSDEvery"].get<std::size_t>();
          }

          std::size_t numberOfBlockElementsMSD{25};
          if (value.contains("NumberOfBlockElementsMSD") && value["NumberOfBlockElementsMSD"].is_number_unsigned())
          {
            numberOfBlockElementsMSD = value["NumberOfBlockElementsMSD"].get<std::size_t>();
          }

          // the lags are in picoseconds for the molecular-dynamics drivers and in cycles (a time step of zero) for
          // the Monte Carlo drivers, as for the end-to-end autocorrelation function below
          const bool msdInPicoseconds = simulationType == SimulationType::MolecularDynamics ||
                                        simulationType == SimulationType::ParallelTemperingMolecularDynamics ||
                                        simulationType == SimulationType::MolecularDynamicsSpatialDecomposition ||
                                        simulationType == SimulationType::Polymerization;
          systems[systemId].propertyMSD = PropertyMeanSquaredDisplacement(
              systems[systemId].numberOfMoleculesPerComponent, systems[systemId].moleculeData.size(),
              msdInPicoseconds ? systems[systemId].timeStep : 0.0, numberOfBlockElementsMSD, sampleMSDEvery,
              writeMSDEvery);
        }
      }

      if (value.contains("ComputeVACF") && value["ComputeVACF"].is_boolean())
      {
        if (value["ComputeVACF"].get<bool>())
        {
          std::size_t sampleVACFEvery{10};
          if (value.contains("SampleVACFEvery") && value["SampleVACFEvery"].is_number_unsigned())
          {
            sampleVACFEvery = value["SampleVACFEvery"].get<std::size_t>();
          }

          std::size_t writeVACFEvery{5000};
          if (value.contains("WriteVACFEvery") && value["WriteVACFEvery"].is_number_unsigned())
          {
            writeVACFEvery = value["WriteVACFEvery"].get<std::size_t>();
          }

          std::size_t numberOfBuffersVACF{20};
          if (value.contains("NumberOfBuffersVACF") && value["NumberOfBuffersVACF"].is_number_unsigned())
          {
            numberOfBuffersVACF = value["NumberOfBuffersVACF"].get<std::size_t>();
          }

          std::size_t bufferLengthVACF{1000};
          if (value.contains("BufferLengthVACF") && value["BufferLengthVACF"].is_number_unsigned())
          {
            bufferLengthVACF = value["BufferLengthVACF"].get<std::size_t>();
          }

          systems[systemId].propertyVACF = PropertyVelocityAutoCorrelationFunction(
              systems[systemId].numberOfMoleculesPerComponent, systems[systemId].moleculeData.size(),
              systems[systemId].timeStep, numberOfBuffersVACF, bufferLengthVACF, sampleVACFEvery, writeVACFEvery);
        }
      }

      // The intra-molecular analyses (molecule properties, shape, backbone, end-to-end autocorrelation
      // function) are component options, parsed in the 'Components' block above; the time step must be
      // known for the autocorrelation function (its lag axis is in picoseconds for the molecular-dynamics
      // drivers and in cycles for the Monte Carlo drivers).
      // (the polymerization driver integrates molecular dynamics as well, a cycle a time step)
      const bool timeAxisInPicoseconds = simulationType == SimulationType::MolecularDynamics ||
                                         simulationType == SimulationType::ParallelTemperingMolecularDynamics ||
                                         simulationType == SimulationType::MolecularDynamicsSpatialDecomposition ||
                                         simulationType == SimulationType::Polymerization;
      systems[systemId].initializeMoleculeProperties(jsonNumberOfBlocks, timeAxisInPicoseconds);

      if (value.contains("ComputeDensityGrid") && value["ComputeDensityGrid"].is_boolean())
      {
        if (value["ComputeDensityGrid"].get<bool>())
        {
          std::size_t sampleDensityGridEvery{10};
          if (value.contains("SampleDensityGridEvery") && value["SampleDensityGridEvery"].is_number_unsigned())
          {
            sampleDensityGridEvery = value["SampleDensityGridEvery"].get<std::size_t>();
          }

          std::size_t writeDensityGridEvery{5000};
          if (value.contains("WriteDensityGridEvery") && value["WriteDensityGridEvery"].is_number_unsigned())
          {
            writeDensityGridEvery = value["WriteDensityGridEvery"].get<std::size_t>();
          }

          int3 densityGridSize{128, 128, 128};
          if (value.contains("DensityGridSize") && value["DensityGridSize"].is_array())
          {
            densityGridSize = parseInt3("DensityGridSize", value["DensityGridSize"]);
          }

          std::vector<std::size_t> densityGridPseudoAtomsList{};
          if (value.contains("DensityGridPseudoAtomsList") && value["DensityGridPseudoAtomsList"].is_array())
          {
            std::vector<std::string> string_list = value["DensityGridPseudoAtomsList"].get<std::vector<std::string>>();
            for (std::string string : string_list)
            {
              std::optional<std::size_t> atomType = systems[systemId].forceField.findPseudoAtom(string);
              // (a name that is no pseudo-atom was left out, and a list of misspelled names was an empty filter:
              // the grid of every atom)
              if (!atomType.has_value())
              {
                throw std::runtime_error(std::format(
                    "[Input reader]: system {}: 'DensityGridPseudoAtomsList' names '{}', which is not a pseudo-atom "
                    "of the force field\n",
                    systemId, string));
              }
              densityGridPseudoAtomsList.push_back(atomType.value());
            }
          }

          PropertyDensityGrid::Normalization norm = PropertyDensityGrid::Normalization::Max;
          if (value.contains("DensityGridNormalization") && value["DensityGridNormalization"].is_string())
          {
            std::string normString = value["DensityGridNormalization"].get<std::string>();
            if (caseInSensStringCompare(normString, "NumberDensity"))
            {
              norm = PropertyDensityGrid::Normalization::NumberDensity;
            }
            else if (caseInSensStringCompare(normString, "Max"))
            {
              norm = PropertyDensityGrid::Normalization::Max;
            }
            else
            {
              // (as the binning below: another word was passed over, and the grid was normalized by its maximum)
              throw std::runtime_error(std::format(
                  "Error: DensityGridNormalization must be 'Max' or 'NumberDensity', got '{}'", normString));
            }
          }

          PropertyDensityGrid::Binning binning = PropertyDensityGrid::Binning::Standard;
          if (value.contains("DensityGridBinning") && value["DensityGridBinning"].is_string())
          {
            std::string binningString = value["DensityGridBinning"].get<std::string>();
            if (caseInSensStringCompare(binningString, "Equitable"))
            {
              binning = PropertyDensityGrid::Binning::Equitable;
            }
            else if (caseInSensStringCompare(binningString, "Standard"))
            {
              binning = PropertyDensityGrid::Binning::Standard;
            }
            else
            {
              throw std::runtime_error(
                  std::format("Error: DensityGridBinning must be 'Standard' or 'Equitable', got '{}'", binningString));
            }
          }

          systems[systemId].propertyDensityGrid = PropertyDensityGrid(
              systems[systemId].framework ? 1 : 0, systems[systemId].components.size(), densityGridSize,
              sampleDensityGridEvery, writeDensityGridEvery, densityGridPseudoAtomsList, norm, binning);
        }
      }

      if (value.contains("OutputPDBMovie") && value["OutputPDBMovie"].is_boolean())
      {
        if (value["OutputPDBMovie"].get<bool>())
        {
          std::size_t sampleMovieEvery{1};
          if (value.contains("SampleMovieEvery") && value["SampleMovieEvery"].is_number_unsigned())
          {
            sampleMovieEvery = value["SampleMovieEvery"].get<std::size_t>();
          }

          bool restrict_to_box{true};
          if (value.contains("RestrictMoviePositionsToBox") && value["RestrictMoviePositionsToBox"].is_boolean())
          {
            restrict_to_box = value["RestrictMoviePositionsToBox"].get<bool>();
          }

          systems[systemId].samplePDBMovie = SampleMovie(systemId, sampleMovieEvery, restrict_to_box, std::nullopt);
        }
      }

      if (value.contains("WriteLammpsData") && value["WriteLammpsData"].is_boolean())
      {
        if (value["WriteLammpsData"].get<bool>())
        {
          std::size_t writeLammpsDataEvery = 10;
          if (value.contains("WriteLammpsDataEvery") && value["WriteLammpsDataEvery"].is_number_unsigned())
          {
            writeLammpsDataEvery = value["WriteLammpsDataEvery"].get<std::size_t>();
          }
          systems[systemId].writeLammpsData = WriteLammpsData(systemId, writeLammpsDataEvery);
        }
      }

      if (value.contains("Ensemble") && value["Ensemble"].is_string())
      {
        std::size_t thermostatChainLength{5};
        std::size_t numberOfRespaSteps{5};
        std::size_t numberOfYoshidaSuzukiSteps{5};
        double timeScaleParameterThermostat{0.15};
        std::size_t barostatChainLength{5};
        double timeScaleParameterBarostat{1.0};

        if (value.contains("ThermostatChainLength") && value["ThermostatChainLength"].is_number_unsigned())
          thermostatChainLength = value["ThermostatChainLength"].get<std::size_t>();
        if (value.contains("BarostatChainLength") && value["BarostatChainLength"].is_number_unsigned())
          barostatChainLength = value["BarostatChainLength"].get<std::size_t>();
        if (value.contains("NumberOfRespaSteps") && value["NumberOfRespaSteps"].is_number_unsigned())
          numberOfRespaSteps = value["NumberOfRespaSteps"].get<std::size_t>();
        if (value.contains("NumberOfYoshidaSuzukiSteps") && value["NumberOfYoshidaSuzukiSteps"].is_number_unsigned())
          numberOfYoshidaSuzukiSteps = value["NumberOfYoshidaSuzukiSteps"].get<std::size_t>();
        if (value.contains("TimeScaleParameterThermostat") && value["TimeScaleParameterThermostat"].is_number())
          timeScaleParameterThermostat = value["TimeScaleParameterThermostat"].get<double>();
        if (value.contains("TimeScaleParameterBarostat") && value["TimeScaleParameterBarostat"].is_number())
          timeScaleParameterBarostat = value["TimeScaleParameterBarostat"].get<double>();
        BarostatCoupling barostatCoupling{BarostatCoupling::Molecular};
        if (value.contains("BarostatCoupling"))
        {
          if (!value["BarostatCoupling"].is_string())
            throw std::runtime_error("[Input reader]: BarostatCoupling must be a string ('Molecular' or 'Atomic')");
          const std::string couplingString = value["BarostatCoupling"].get<std::string>();
          const std::optional<BarostatCoupling> parsedCoupling = barostatCouplingFromString(couplingString);
          if (!parsedCoupling.has_value())
            throw std::runtime_error(std::format(
                "[Input reader]: unknown 'BarostatCoupling' '{}'; expected 'Molecular' or 'Atomic'", couplingString));
          barostatCoupling = parsedCoupling.value();
        }
        if (thermostatChainLength == 0 || barostatChainLength == 0 || numberOfRespaSteps == 0)
          throw std::runtime_error(
              "[Input reader]: thermostat/barostat chain lengths and NumberOfRespaSteps must be positive");
        // the thermostat masses scale with its time-scale squared: zero divides by zero on the first step
        if (!isFiniteValue(timeScaleParameterThermostat) || !(timeScaleParameterThermostat > 0.0))
          throw std::runtime_error(
              std::format("[Input reader]: 'TimeScaleParameterThermostat' must be a finite positive number, got {}\n",
                          timeScaleParameterThermostat));

        std::string ensembleString = value["Ensemble"].get<std::string>();
        const std::optional<MolecularDynamicsEnsemble> ensemble = molecularDynamicsEnsembleFromString(ensembleString);
        if (!ensemble.has_value())
          throw std::runtime_error(std::format(
              "[Input reader]: unknown MD 'Ensemble' '{}'; expected NVE, NVT, NPT, NPTPR, MuVT, MuPT, or MuPTPR",
              ensembleString));
        systems[systemId].molecularDynamicsEnsemble = ensemble.value();
        if (molecularDynamicsUsesThermostat(ensemble.value()))
        {
          systems[systemId].thermostat =
              Thermostat(systems[systemId].temperature, systems[systemId].timeStep,
                         systems[systemId].translationalDegreesOfFreedom, systems[systemId].rotationalDegreesOfFreedom,
                         thermostatChainLength, numberOfYoshidaSuzukiSteps, timeScaleParameterThermostat);
          systems[systemId].thermostat->numberOfRespaSteps = numberOfRespaSteps;
        }
        // how the temperature is held: the Nose-Hoover chain (the default) or a Langevin thermostat
        if (value.contains("Thermostat"))
        {
          if (!value["Thermostat"].is_string())
            throw std::runtime_error("[Input reader]: 'Thermostat' must be a string (\"NoseHoover\" or \"Langevin\")\n");
          const std::string thermostatString = value["Thermostat"].get<std::string>();
          const bool langevin = caseInSensStringCompare(thermostatString, "Langevin");
          if (!langevin && !caseInSensStringCompare(thermostatString, "NoseHoover"))
            throw std::runtime_error(std::format(
                "[Input reader]: unknown 'Thermostat' '{}'; expected \"NoseHoover\" or \"Langevin\"\n",
                thermostatString));
          if (langevin)
          {
            if (!systems[systemId].thermostat.has_value())
              throw std::runtime_error(std::format(
                  "[Input reader]: 'Thermostat' : \"Langevin\" needs a thermostatted 'Ensemble' (not '{}')\n",
                  ensembleString));
            double friction{1.0};
            if (value.contains("LangevinFriction"))
            {
              if (!value["LangevinFriction"].is_number() || !(value["LangevinFriction"].get<double>() > 0.0))
                throw std::runtime_error("[Input reader]: 'LangevinFriction' must be a positive number [1/ps]\n");
              friction = value["LangevinFriction"].get<double>();
            }
            systems[systemId].thermostat->type = Thermostat::Type::Langevin;
            systems[systemId].thermostat->langevinFriction = friction;
            // a Langevin thermostat does not conserve the momentum of the system
            systems[systemId].updateCenterOfMassConstraint();
          }
        }
        if (molecularDynamicsHasParticleExchange(ensemble.value()))
        {
          const bool hasChemicalPotentials = std::ranges::any_of(
              jsonChemicalPotentials[systemId], [](const std::optional<double>& mu) { return mu.has_value(); });
          if (!hasChemicalPotentials && (!value.contains("ExternalPressure") || !value["ExternalPressure"].is_number()))
            throw std::runtime_error(
                "[Input reader]: MuVT/MuPT/MuPTPR requires a numeric ExternalPressure or component ChemicalPotentials");
          const bool hasSwapComponent = std::ranges::any_of(systems[systemId].components, [](const Component& component) {
            return component.mc_moves_probabilities.getProbability(Move::Types::SwapCBMC) > 0.0;
          });
          if (!hasSwapComponent)
            throw std::runtime_error(
                "[Input reader]: MuVT/MuPT/MuPTPR requires SwapProbability > 0 for at least one component");
        }
        if (molecularDynamicsUsesIsotropicBarostat(ensemble.value()) ||
            molecularDynamicsUsesFlexibleBarostat(ensemble.value()))
        {
          // (with component chemical potentials the reservoir sets the pressure, and 'ExternalPressure' is refused
          // next to them: asked for here all the same, MuPT and MuPTPR could not be run with chemical potentials)
          const bool reservoirPressure =
              molecularDynamicsHasParticleExchange(ensemble.value()) &&
              std::ranges::any_of(jsonChemicalPotentials[systemId],
                                  [](const std::optional<double>& mu) { return mu.has_value(); });
          if (!reservoirPressure && (!value.contains("ExternalPressure") || !value["ExternalPressure"].is_number()))
            throw std::runtime_error("[Input reader]: NPT/NPTPR/MuPT/MuPTPR requires a numeric ExternalPressure");
          if (value.contains("ExternalPressureX") || value.contains("ExternalPressureY") ||
              value.contains("ExternalPressureZ"))
            throw std::runtime_error(
                "[Input reader]: NPT/NPTPR/MuPT/MuPTPR supports hydrostatic ExternalPressure only");
          CellMinimizationType cellType = systems[systemId].cellMinimizationType;
          if (molecularDynamicsUsesIsotropicBarostat(ensemble.value())) cellType = CellMinimizationType::Isotropic;
          if (molecularDynamicsUsesFlexibleBarostat(ensemble.value()) && cellType == CellMinimizationType::Fixed)
            cellType = CellMinimizationType::Regular;
          systems[systemId].thermobarostat = Thermobarostat(
              ensemble.value(), cellType, systems[systemId].monoclinicAngleType, systems[systemId].temperature,
              systems[systemId].pressure, systems[systemId].timeStep, systems[systemId].translationalDegreesOfFreedom,
              barostatChainLength, numberOfYoshidaSuzukiSteps, timeScaleParameterBarostat);
          systems[systemId].thermobarostat->numberOfRespaSteps = numberOfRespaSteps;
          systems[systemId].thermobarostat->coupling = barostatCoupling;
        }
      }

      if (value.contains("ComputeElasticConstantsFromFluctuations"))
      {
        if (!value["ComputeElasticConstantsFromFluctuations"].is_boolean())
          throw std::runtime_error("[Input reader]: ComputeElasticConstantsFromFluctuations must be a boolean");
        if (value["ComputeElasticConstantsFromFluctuations"].get<bool>())
        {
          std::size_t sampleEvery = 100;
          if (value.contains("ElasticConstantsSampleEvery"))
          {
            if (!value["ElasticConstantsSampleEvery"].is_number_unsigned())
              throw std::runtime_error("[Input reader]: ElasticConstantsSampleEvery must be a positive integer");
            sampleEvery = value["ElasticConstantsSampleEvery"].get<std::size_t>();
          }
          if (sampleEvery == 0)
            throw std::runtime_error("[Input reader]: ElasticConstantsSampleEvery must be positive");
          if (simulationType != SimulationType::MolecularDynamics ||
              systems[systemId].molecularDynamicsEnsemble != MolecularDynamicsEnsemble::NVT)
            throw std::runtime_error(
                "[Input reader]: stress-fluctuation elastic constants currently require NVT molecular dynamics");
          if (systems[systemId].hasExternalField)
            throw std::runtime_error(
                "[Input reader]: stress-fluctuation elastic constants do not support external fields");
          if (systems[systemId].forceField.computePolarization)
            throw std::runtime_error(
                "[Input reader]: stress-fluctuation elastic constants do not support polarization");
          systems[systemId].propertyElasticConstantsFluctuation =
              PropertyElasticConstantsFluctuation(jsonNumberOfBlocks);
          systems[systemId].elasticConstantsSampleEvery = sampleEvery;
        }
      }

      if (value.contains("HybridMCUseForceEngine") && value["HybridMCUseForceEngine"].is_boolean())
      {
        systems[systemId].hybridMCUseForceEngine = value["HybridMCUseForceEngine"].get<bool>();
      }
      systems[systemId].forceEngineSettings = spatialDecompositionSettings;
      systems[systemId].cbmcDevice = cbmcDevice;
      if (value.contains("HybridMCMoveNumberOfSteps") && value["HybridMCMoveNumberOfSteps"].is_number_unsigned())
      {
        systems[systemId].numberOfHybridMCSteps = value["HybridMCMoveNumberOfSteps"].get<std::size_t>();
        // a trajectory of no steps proposes the configuration it started from: always accepted, and the time step
        // was tuned up to its limit on that
        if (systems[systemId].numberOfHybridMCSteps == 0)
        {
          throw std::runtime_error("[Input reader]: 'HybridMCMoveNumberOfSteps' must be at least 1\n");
        }
      }
      // the time step of the hybrid move, with or without a number of steps given (it was read only with one)
      if (value.contains("TimeStep") && value["TimeStep"].is_number())
      {
        systems[systemId].mc_moves_statistics.setMaxChange(Move::Types::HybridMC, value["TimeStep"].get<double>());
      }

      systemId++;
    }
  }

  // Post-compute
  // ========================================================

  for (System& system : systems)
  {
    system.printMoveStatistics = printMoveStatistics;
    // A minimization restart can supply the boundary. Its placeholder cell may contain an isolated cluster.
    if (!(restartFromBinary && simulationType == SimulationType::Minimization && system.usesMBX() &&
          !system.mbx.minimizationBoundarySpecified))
      system.checkMinimumImageCutOffs();
  }

  // for (std::size_t i = 0uz; i < systems.size(); ++i)
  //{
  //   systems[i].maxIsothermTerms = 0uz;
  //   if (!systems[i].components.empty())
  //   {
  //     std::vector<Component>::iterator maxIsothermTermsIterator = std::max_element(
  //         systems[i].components.begin(), systems[i].components.end(),
  //         [](Component& lhs, Component& rhs) { return lhs.isotherm.numberOfSites < rhs.isotherm.numberOfSites; });
  //     systems[i].maxIsothermTerms = maxIsothermTermsIterator->isotherm.numberOfSites;
  //   }
  // }

  if (simulationType == SimulationType::MonteCarloTransitionMatrix)
  {
    for (std::size_t i = 0uz; i < systems.size(); ++i)
    {
      systems[i].tmmc.doTMMC = true;
      configureComponentMacrostates(systems[i], parsed_data, i, restartFromBinary);
      configureJointDiagnostics(*this, systems[i], parsed_data);
      if (parsed_data.contains("TMMCUpdateEvery")) systems[i].tmmc.updateTMEvery = tmmcUpdateEvery;
      systems[i].tmmc.useTMBias = true;
      // 'TMMCUpdateEvery' reached only ParallelTMMC: here it was read and dropped, and the bias was rebuilt every
      // million steps whatever was asked (never, in a shorter run)
      if (tmmcUpdateEveryGiven) systems[i].tmmc.updateTMEvery = tmmcUpdateEvery;
      // per-box statistics files: with several boxes (Gibbs TMMC) each wrote over the one before
      if (systems.size() > 1uz)
      {
        systems[i].tmmc.statisticsFileName = std::format("tmmc/tmmc_statistics.s{}.txt", i);
      }
      // the (N, lambda) chain is that of the tracked component, the adsorbate (a cation beside it is a
      // component too, but not what the matrix is of)
      if (!systems[i].tmmc.joint && !systems[i].components.empty())
      {
        const Component& component = systems[i].components[systems[i].tmmcComponent()];
        const bool usesCFCMCSwap =
            component.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
            component.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0;
        if (usesCFCMCSwap && component.lambdaGC.numberOfSamplePoints > 1uz)
        {
          systems[i].tmmc.numberOfLambdaBins = component.lambdaGC.numberOfSamplePoints;
        }
      }
    }
  }

  // Checks
  // ========================================================

  // The Monte Carlo moves are drawn from the move tables of the components, into which the system moves (volume,
  // hybrid MC, Gibbs volume, ...) are merged: a system without components draws no move at all, and its system
  // moves never ran (the number of steps per cycle was zero) without a word.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    if (systems[i].components.empty() &&
        std::ranges::any_of(systems[i].mc_moves_probabilities.probabilities, [](double p) { return p > 0.0; }))
    {
      throw std::runtime_error(std::format(
          "[Input reader]: system {} enables system Monte Carlo moves but has no components, and the Monte Carlo "
          "moves are drawn per component\n",
          i));
    }
  }

  // The time-correlation properties (MSD, VACF, end-to-end ACF) follow each molecule of a continuous trajectory by
  // its index within its component (a replica-exchange swap carries them along with the configuration). A move
  // that changes the molecules of a component breaks that: an identity change or a reaction moves a molecule
  // from one component to another, an insertion or deletion renumbers the molecules, and a CFCMC swap exchanges
  // the fractional molecule with an integer one. The samplers notice only a change of the total number of
  // molecules: at the same total (A <-> B, an insertion and a deletion between two samples, a fractional
  // molecule made whole) they went on with the indices and the per-component counts of the start.
  // (System::timeCorrelationUnsupportedReason, also checked by the drivers for systems built programmatically.) In
  // the Monte Carlo drivers the moves are the trajectory of the MSD: a random translation or a reinsertion makes it
  // jump. The molecular-dynamics drivers perform their Monte Carlo moves before the sampling only.
  const bool movesDuringSampling = simulationType != SimulationType::MolecularDynamics &&
                                   simulationType != SimulationType::ParallelTemperingMolecularDynamics &&
                                   simulationType != SimulationType::MolecularDynamicsSpatialDecomposition &&
                                   simulationType != SimulationType::Polymerization;
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    if (const std::optional<std::string> reason = systems[i].timeCorrelationUnsupportedReason(movesDuringSampling))
    {
      throw std::runtime_error(std::format("[Input reader]: system {}: {}\n", i, reason.value()));
    }
  }

  // The in-cycle replica exchange swaps the molecule configurations only: a framework with mobile atoms would keep
  // its own deformed coordinates and rigid-group state, paired with the molecules of the other replica. The
  // parallel-tempering drivers refuse it up front; so is the swap move here (it was refused at every attempt
  // without a word).
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    // with one system the pair of the swap is that system twice: it was exchanged with itself, always accepted,
    // and its molecules came out of the exchange twice over
    // (the transition-matrix runs refuse the move itself, below)
    if (systems[i].mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0 && systems.size() < 2uz &&
        !systems[i].tmmc.doTMMC && simulationType != SimulationType::ParallelTMMC)
    {
      throw std::runtime_error(std::format(
          "[Input reader]: system {}: 'ParallelTemperingSwapProbability' needs a second system to swap with\n", i));
    }
    // Boxes of different size are exchanged between systems that sample their volume. A system at constant
    // volume has no pressure in its ensemble and keeps its box: exchanged with a neighbour of another size the
    // boxes wandered over the systems, weighted with an input pressure that plays no part in them. (The
    // parallel-tempering drivers have their own swaps; this is the swap move of a Monte Carlo run.)
    if (systems[i].mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0 &&
        simulationType == SimulationType::MonteCarlo && !systems[i].framework.has_value())
    {
      auto samplesVolume = [](const System& system)
      {
        return system.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
               system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0;
      };
      for (std::size_t j : {i - 1uz, i + 1uz})
      {
        if (j >= systems.size()) continue;
        if (systems[i].simulationBox.cell == systems[j].simulationBox.cell) continue;
        if (samplesVolume(systems[i]) && samplesVolume(systems[j])) continue;
        throw std::runtime_error(std::format(
            "[Input reader]: systems {} and {} have boxes of different size and are not both given a volume move: "
            "'ParallelTemperingSwapProbability' would exchange the boxes of systems at constant volume\n",
            i, j));
      }
    }
    if (systems[i].mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0 &&
        systems[i].framework.has_value() && systems[i].framework->hasMobileAtoms())
    {
      throw std::runtime_error(std::format(
          "[Input reader]: system {}: 'ParallelTemperingSwapProbability' is not supported with a flexible or mixed "
          "framework\n",
          i));
    }
  }

  // The volume moves scale the molecules by their centres of mass and leave every framework atom where it is: with a
  // framework they would tear its periodicity at the first accepted move (the framework is not scaled, its grids and
  // stored structure factor not rebuilt, and the Jacobian counts the guests only), as the molecular-dynamics
  // barostats and the Gibbs volume move refuse as well.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    if (!systems[i].framework.has_value()) continue;
    for (const auto& [move, name] :
         {std::pair{Move::Types::VolumeChange, "VolumeMoveProbability"},
          std::pair{Move::Types::AnisotropicVolumeChange, "AnisotropicVolumeMoveProbability"}})
    {
      if (systems[i].mc_moves_probabilities.getProbability(move) > 0.0)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: system {} has a framework, which the volume move ('{}') would not scale\n", i, name));
      }
    }
  }

  // The Gibbs volume move of a system scales its own box and that of the neighbour it is paired with (see
  // randomPairAdjacentIntegers): a box is scaled by it when either of the two enables it. The boxes are told, for
  // 'System::volumeFluctuates' of whatever reads it before a driver brings the rest of the Gibbs state up to date.
  System::shareGibbsVolumeExchange(systems);
  const auto scaledByGibbsVolume = [&](std::size_t i)
  {
    for (std::size_t j : {i - 1uz, i, i + 1uz})
    {
      if (j < systems.size() && systems[j].mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0)
      {
        return true;
      }
    }
    return false;
  };
  const auto scaledByVolumeMove = [&](std::size_t i, Move::Types move)
  {
    return move == Move::Types::GibbsVolume ? scaledByGibbsVolume(i)
                                            : systems[i].mc_moves_probabilities.getProbability(move) > 0.0;
  };
  // A tabulated external field is laid out on the box the simulation starts with: the volume moves scale the box
  // without rebuilding the grid, so the atoms would read a field of the old cell (and a restart, which rebuilds the
  // grid on the new box, would change the energy surface).
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    const bool tabulatedField =
        systems[i].hasExternalField &&
        (systems[i].forceField.settings.useExternalFieldGrid ||
         systems[i].forceField.potentialEnergySurfaceType == ForceField::PotentialEnergySurfaceType::GridFile);
    if (!tabulatedField) continue;
    for (const auto& [move, name] :
         {std::pair{Move::Types::VolumeChange, "VolumeMoveProbability"},
          std::pair{Move::Types::AnisotropicVolumeChange, "AnisotropicVolumeMoveProbability"},
          std::pair{Move::Types::GibbsVolume, "GibbsVolumeMoveProbability"}})
    {
      if (scaledByVolumeMove(i, move))
      {
        throw std::runtime_error(std::format(
            "[Input reader]: system {} has an external field on a grid, which the volume move ('{}') would not "
            "rebuild for the new box; use the analytic field without 'UseExternalFieldGrid'\n",
            i, name));
      }
    }
  }

  // An automatic Coulomb cut-off follows the box at every volume move. With a finite-cutoff charge method (Wolf,
  // the shifted-force methods, zero dipole) the molecule then carries a self energy that depends on the volume
  // through the cut-off. The volume moves weigh that energy; the moves that exchange molecules with a reservoir or
  // another box take it off as part of the ideal-gas reference ('System::isolatedChargeCorrectionEnergy'). The two
  // kinds of move then sample different distributions: around the cycle insert, change the volume, delete, change
  // it back, the acceptance ratios leave the Boltzmann factor of the change of that self energy. (The Ewald
  // summation has no such energy, and the automatic van der Waals cut-off no such reference.)
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    const ForceField& forceField = systems[i].forceField;
    if (!forceField.usesRealSpaceChargeCorrections() || !forceField.cutOffCoulombAutomatic) continue;
    // the reaction moves insert and remove their participants as well (divided by the ideal-gas weights, which
    // carry the same self energy), though 'swappable' leaves them out
    const bool reactionMoves = std::ranges::any_of(
        std::array{Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC,
                   Move::Types::ReactionConventionalCBCFCMC, Move::Types::ReactionCFCMC, Move::Types::ReactionCBCFCMC},
        [&](Move::Types move) { return systems[i].mc_moves_probabilities.getProbability(move) > 0.0; });
    const auto reacts = [&](std::size_t componentId)
    {
      return reactionMoves &&
             std::ranges::any_of(systems[i].reactions.list,
                                 [&](const Reaction& reaction)
                                 {
                                   return (componentId < reaction.reactantStoichiometry.size() &&
                                           reaction.reactantStoichiometry[componentId] > 0uz) ||
                                          (componentId < reaction.productStoichiometry.size() &&
                                           reaction.productStoichiometry[componentId] > 0uz);
                                 });
    };
    bool exchangesChargedMolecules = false;
    for (std::size_t componentId = 0uz; componentId < systems[i].components.size(); ++componentId)
    {
      const Component& component = systems[i].components[componentId];
      // a Widom probe divides by the same ideal-gas weight (computed once, at the cut-off of the first box)
      const bool probed = std::ranges::any_of(
          std::array{Move::Types::Widom, Move::Types::WidomCFCMC, Move::Types::WidomCBCFCMC},
          [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
      if ((component.swappable || probed || reacts(componentId)) &&
          std::ranges::any_of(component.atoms, [](const Atom& atom) { return atom.charge != 0.0; }))
      {
        exchangesChargedMolecules = true;
      }
    }
    if (!exchangesChargedMolecules) continue;
    for (const auto& [move, name] :
         {std::pair{Move::Types::VolumeChange, "VolumeMoveProbability"},
          std::pair{Move::Types::AnisotropicVolumeChange, "AnisotropicVolumeMoveProbability"},
          std::pair{Move::Types::GibbsVolume, "GibbsVolumeMoveProbability"}})
    {
      if (scaledByVolumeMove(i, move))
      {
        throw std::runtime_error(std::format(
            "[Input reader]: system {} combines a volume move ('{}') with moves that insert or remove charged "
            "molecules under a finite-cutoff charge method and an automatic Coulomb cut-off (it would follow the "
            "box, and with it the self energy the insertions take off); give 'CutOffCoulomb' a value\n",
            i, name));
      }
    }
  }

  // The Gibbs moves pair a system with a neighbour in the list of systems (see randomPairAdjacentIntegers): with a
  // single system the pair is that system twice, and the volume exchange then scaled it before saving it as the
  // second system, so a rejection restored the trial box. Both boxes are at one temperature, and the volume
  // exchange scales molecules, which a framework is not.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    const bool volumeExchange = systems[i].mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0;
    const bool transfer = std::ranges::any_of(
        systems[i].components,
        [](const Component& component)
        {
          return std::ranges::any_of(
              std::array{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC, Move::Types::GibbsSwapCFCMC,
                         Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
                         Move::Types::GibbsConventionalCBCFCMC, Move::Types::GibbsIdentityChangeCBMC},
              [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
        });
    if (!volumeExchange && !transfer) continue;
    if (systems.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Input reader]: system {} enables a Gibbs move, which needs a second system\n", i));
    }
    for (std::size_t j : {i - 1uz, i + 1uz})
    {
      if (j >= systems.size()) continue;
      if (std::fabs(systems[i].temperature - systems[j].temperature) > 1.0e-10 * systems[i].temperature)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: systems {} and {} are paired by the Gibbs moves but have different temperatures\n", i, j));
      }
      // A flexible charged molecule under a finite-cutoff charge method has an ideal-gas Rosenbluth weight that
      // depends on the Coulomb cut-off of the box (the self term and the excluded pairs of the isolated molecule).
      // The CBMC transfers leave the weights out as cancelling between the boxes; with two cut-offs they do not,
      // and the transfers sampled a chemical potential shifted between the boxes. (Rigid and single-site molecules
      // have the exact correction, 'System::logIsolatedChargeWeightOfRigidComponent'.)
      if (systems[i].forceField.usesRealSpaceChargeCorrections() &&
          std::abs(systems[i].forceField.cutOffCoulomb - systems[j].forceField.cutOffCoulomb) >
              1.0e-10 * std::max(1.0, systems[i].forceField.cutOffCoulomb))
      {
        // (the identity change grows its partner species as well: a rigid or uncharged component that changes
        // into a flexible charged one transfers that one, which the check of the moves of each component missed)
        std::vector<bool> identityChangePartner(systems[i].components.size(), false);
        for (const Component& component : systems[i].components)
        {
          if (!(component.mc_moves_probabilities.getProbability(Move::Types::GibbsIdentityChangeCBMC) > 0.0)) continue;
          for (std::size_t partner : component.gibbsIdentityChanges)
          {
            if (partner < identityChangePartner.size()) identityChangePartner[partner] = true;
          }
        }
        for (std::size_t componentId = 0; componentId != systems[i].components.size(); ++componentId)
        {
          const Component& component = systems[i].components[componentId];
          const bool cbmcTransfer =
              identityChangePartner[componentId] ||
              std::ranges::any_of(
                  std::array{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC,
                             Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCBCFCMC,
                             Move::Types::GibbsIdentityChangeCBMC},
                  [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
          const bool flexible = !component.rigid && component.atoms.size() > 1uz;
          const bool charged =
              std::ranges::any_of(component.atoms, [](const Atom& atom) { return atom.charge != 0.0; });
          if (cbmcTransfer && flexible && charged)
          {
            throw std::runtime_error(std::format(
                "[Input reader]: systems {} and {} have Coulomb cut-offs of {} and {} Angstrom under a finite-cutoff "
                "charge method, and the flexible component '{}' is transferred between them by a CBMC Gibbs move: "
                "its ideal-gas weight differs between the boxes and is not accounted for. Give both systems the "
                "same 'CutOffCoulomb', or use 'GibbsSwapCFCMCProbability'\n",
                i, j, systems[i].forceField.cutOffCoulomb, systems[j].forceField.cutOffCoulomb, component.name));
          }
        }
      }
      if (volumeExchange && (systems[i].framework.has_value() || systems[j].framework.has_value()))
      {
        throw std::runtime_error(std::format(
            "[Input reader]: the Gibbs volume move of system {} would scale a framework (systems {} and {})\n", i, i,
            j));
      }
    }
  }

  // The conventional Gibbs CFCMC moves keep one fractional molecule in each box, on one shared lambda:
  // lambda_A + lambda_B = 1, in grid points bin_A + bin_B = points - 1, so that both cross a boundary of the grid in
  // the same step (one box gains the molecule the other loses). Among three boxes the middle one would be the
  // partner of two: the sum rule cannot hold for both pairs after a single step, and one box then crosses while its
  // partner does not, which creates or destroys a molecule.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    for (const Component& component : systems[i].components)
    {
      for (const auto& [move, keyword] :
           {std::pair{Move::Types::GibbsConventionalCFCMC, "GibbsConventionalCFCMCProbability"},
            std::pair{Move::Types::GibbsConventionalCBCFCMC, "GibbsConventionalCBCFCMCProbability"}})
      {
        if (!(component.mc_moves_probabilities.getProbability(move) > 0.0)) continue;
        if (systems.size() != 2uz)
        {
          throw std::runtime_error(std::format(
              "[Input reader]: '{}' (system {}, component '{}') needs exactly two systems, {} were declared; the "
              "two fractional molecules of the move share one lambda, which pairs two boxes only. Use "
              "'GibbsSwapCBMCProbability' or 'GibbsSwapCFCMCProbability' among three or more boxes.\n",
              keyword, i, component.name, systems.size()));
        }
      }
    }
  }

  // The Gibbs CFCMC moves of a component index the fractional molecule of the move in both boxes of a pair, and the
  // drivers pair every system with its neighbours in the list. A box that did not allocate the slot (the move not
  // enabled on that component there) was indexed out of bounds; the serial swap starts its one active fractional
  // molecule in the first box, so without the slot there no box held it and the move did nothing. A component
  // transferred by a Gibbs CFCMC move must therefore have its slot in every system.
  for (const auto& [slots, keyword] :
       {std::pair{&System::numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC,
                  "GibbsSwapCFCMCProbability' or 'GibbsSwapCBCFCMCProbability"},
        std::pair{&System::numberOfGibbsFractionalMoleculesPerComponent_CFCMC,
                  "GibbsConventionalCFCMCProbability' or 'GibbsConventionalCBCFCMCProbability"}})
  {
    for (std::size_t i = 0uz; i < systems.size(); ++i)
    {
      const std::vector<std::size_t>& slotsOfSystem = systems[i].*slots;
      for (std::size_t componentId = 0uz; componentId < slotsOfSystem.size(); ++componentId)
      {
        if (slotsOfSystem[componentId] == 0uz) continue;
        for (std::size_t j = 0uz; j < systems.size(); ++j)
        {
          const std::vector<std::size_t>& slotsOfOther = systems[j].*slots;
          if (componentId < slotsOfOther.size() && slotsOfOther[componentId] > 0uz) continue;
          throw std::runtime_error(std::format(
              "[Input reader]: component {} ('{}') is transferred by a Gibbs CFCMC move in system {} but not in "
              "system {}; the move needs the fractional molecule in every box it pairs: give '{}' a value in all "
              "systems\n",
              componentId, systems[i].components[componentId].name, i, j, keyword));
        }
      }
    }
  }

  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    for (std::size_t reactionId = 0uz; const Reaction& reaction : systems[i].reactions.list)
    {
      if (reaction.reactantStoichiometry.size() != systems[i].numerOfAdsorbateComponents() ||
          reaction.productStoichiometry.size() != systems[i].numerOfAdsorbateComponents())
      {
        throw std::runtime_error(
            std::format("Error [Reaction {}]: mismatch Stoichiometry ({} given not equal"
                        "to twice the number of components {})\n",
                        reactionId, reaction.productStoichiometry.size() + reaction.reactantStoichiometry.size(),
                        2uz * systems[i].numerOfAdsorbateComponents()));
      }

      ++reactionId;
    }
  }

  // Of the components only the histograms that drive a fractional molecule take a dU/dlambda group, the ones the
  // system gave a group to when it was made ('System::assignDUdlambdaGroups'). Every histogram that asks for
  // dU/dlambda used to be counted here: a component with 'ThermodynamicIntegration' but without a
  // fractional-molecule move took a group in this count that the system never hands out, and a set of reactions
  // that fits was refused.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    std::size_t numberOfDUDlambda{0uz};
    for (std::size_t j = 0uz; j < systems[i].components.size(); ++j)
    {
      const Component& component = systems[i].components[j];
      for (const PropertyLambdaProbabilityHistogram* histogram :
           {&component.lambdaGC, &component.lambdaGibbs, &component.lambdaPairSwap, &component.lambdaPairSwapCB,
            &component.lambdaGroupSwap, &component.lambdaGroupSwapCB})
      {
        if (histogram->computeDUdlambda && histogram->dUdlambdaGroupId != 0) ++numberOfDUDlambda;
      }
    }
    // serial Rx/CFC reactions consume one dU/dlambda group; parallel Rx/CFC reactions consume two
    // (reactants coupled at 1-lambda and products at lambda need separate accumulators)
    for (const Reaction& reaction : systems[i].reactions.list)
    {
      if (reaction.isSerialRxCFC())
      {
        numberOfDUDlambda += 1;
      }
      else if (reaction.isParallelRxCFC())
      {
        numberOfDUDlambda += 2;
      }
    }
    if (numberOfDUDlambda > maximumNumberOfDUDlambdaGroups)
    {
      throw std::runtime_error(
          std::format("Error [System {}]: too many thermodynamic integrations present "
                      "({} requested, at most {} lambda coordinates can be followed simultaneously)\n",
                      i, numberOfDUDlambda, maximumNumberOfDUDlambdaGroups));
    }
  }

  // for (std::size_t i = 0uz; i < systems.size(); ++i)
  //{
  //   double sum = 0.0;
  //   for (std::size_t j = 0uz; j < systems[i].components.size(); ++j)
  //   {
  //     if (systems[i].components[j].type != Component::Type::Cation)
  //     {
  //       sum += systems[i].components[j].molFraction;
  //     }
  //   }
  //   if (std::abs(sum - 1.0) > 1e-15)
  //   {
  //     for (std::size_t j = 0uz; j < systems[i].components.size(); ++j)
  //     {
  //       if (systems[i].components[j].type != Component::Type::Cation)
  //       {
  //         systems[i].components[j].molFraction /= sum;
  //       }
  //     }
  //   }
  // }

  // for (std::size_t i = 0uz; i < systems.size(); ++i)
  //{
  //   systems[i].numberOfCarrierGases = 0uz;
  //   systems[i].carrierGasComponent = 0uz;
  //   for (std::size_t j = 0uz; j < systems[i].components.size(); ++j)
  //   {
  //     if (systems[i].components[j].isCarrierGas)
  //     {
  //       systems[i].carrierGasComponent = j;
  //       std::vector<double> values{1.0, 0.0};
  //       const Isotherm isotherm = Isotherm(Isotherm::Type::Langmuir, values, 2);
  //       systems[i].components[systems[i].carrierGasComponent].isotherm.add(isotherm);
  //       systems[i].components[systems[i].carrierGasComponent].isotherm.numberOfSites = 1;

  //      systems[i].numberOfCarrierGases++;
  //    }
  //  }

  //  if (simulationType == SimulationType::Breakthrough)
  //  {
  //    if (systems[i].numberOfCarrierGases == 0uz)
  //    {
  //      throw std::runtime_error("Error [Breakthrough]: no carrier gas component present\n");
  //    }
  //    if (systems[i].numberOfCarrierGases > 1)
  //    {
  //      throw std::runtime_error(
  //          "Error [Breakthrough]: multiple carrier gas component present (there can be only one)\n");
  //    }
  //  }
  //}

  // 'ParallelTMMC' samples the same one-dimensional transition matrix, so the moves that do not fit
  // it are refused there as well. It only switches tmmc.doTMMC on further down, with its own checks of
  // the components and of the molecules created (its walkers are grown into their windows, so what is
  // created need not lie in the macrostate range), which is why it is named here and not left to the flag.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    if (systems[i].tmmc.doTMMC || parallelTMMC)
    {
      // the macrostate is the count of the one adsorbate; cations beside it are allowed (their moves are
      // neither biased by nor recorded in the matrix, see System::tmmcTracks)
      if (!parallelTMMC && !systems[i].tmmc.joint && systems[i].adsorbateComponentCount() > 1)
      {
        throw std::runtime_error("Error: Multiple adsorbate components for TMMC not yet implemented.\n");
      }

      const std::array unsupportedSystemMoves{
          std::pair{Move::Types::ReactionCBMC, "ReactionCBMCProbability"},
          std::pair{Move::Types::ReactionConventionalCFCMC, "ReactionConventionalCFCMCProbability"},
          std::pair{Move::Types::ReactionConventionalCBCFCMC, "ReactionConventionalCBCFCMCProbability"},
          std::pair{Move::Types::ReactionCFCMC, "ReactionCFCMCProbability"},
          std::pair{Move::Types::ReactionCBCFCMC, "ReactionCBCFCMCProbability"},
          std::pair{Move::Types::ParallelTempering, "ParallelTemperingSwapProbability"}};
      for (const auto& [move, keyword] : unsupportedSystemMoves)
      {
        if (systems[i].mc_moves_probabilities.getProbability(move) != 0.0)
        {
          throw std::runtime_error(
              std::format("Error [TMMC, system {}]: '{}' must be zero; move '{}' is incompatible with the "
                          "current one-dimensional nearest-neighbor TMMC macrostate (only N -> N and N -> N +/- 1 "
                          "transitions are supported).\n",
                          i, keyword, Move::moveNames[std::to_underlying(move)]));
        }
      }

      const std::array unsupportedComponentMoves{
          std::pair{Move::Types::IdentityChangeCBMC, "IdentityChangeProbability"},
          std::pair{Move::Types::GibbsIdentityChangeCBMC, "GibbsIdentityChangeProbability"}};
      for (std::size_t componentId = 0uz; componentId < systems[i].components.size(); ++componentId)
      {
        const Component& component = systems[i].components[componentId];
        for (const auto& [move, keyword] : unsupportedComponentMoves)
        {
          if (component.mc_moves_probabilities.getProbability(move) != 0.0)
          {
            throw std::runtime_error(
                std::format("Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero; move '{}' is "
                            "incompatible with the current one-dimensional nearest-neighbor TMMC macrostate "
                            "(only N -> N and N -> N +/- 1 transitions are supported).\n",
                            i, componentId, component.name, keyword, Move::moveNames[std::to_underlying(move)]));
          }
        }
      }

      // On the (N, lambda) chain of SwapCFCMC/SwapCBCFCMC the only steps are the lambda hops and the
      // endpoint crossings; an integer swap (N -> N +/- 1 with the chain's lambda unchanged) jumps
      // (N, k) -> (N +/- 1, k), which the tridiagonal matrix cannot hold: it would be recorded on the (N, k) row
      // as a lambda step and biased by the endpoint crossing. The Gibbs transfers are such jumps as well (see
      // System::tmmcTracksIntegerSwap). The chain is decided here from the moves (ParallelTMMC sets the bins
      // further down), so that both drivers refuse the mix.
      const std::size_t trackedComponent = systems[i].tmmcComponent();
      if (trackedComponent < systems[i].components.size())
      {
        const Component& tracked = systems[i].components[trackedComponent];
        // The CFCMC pair and group swaps walk their lambda inside one macrostate of the N chain, biased by their
        // own Wang-Landau factors, which the matrix cannot see; only as a direct crossing (a single bin) are they
        // its steps (System::cfcmcSwapFitsTMMC).
        const std::array cfcmcPairGroupMoves{
            std::tuple{Move::Types::PairSwapCFCMC, "CFCMC_PairSwapProbability", &tracked.lambdaPairSwap},
            std::tuple{Move::Types::PairSwapCBCFCMC, "CFCMC_CBMC_PairSwapProbability", &tracked.lambdaPairSwapCB},
            std::tuple{Move::Types::GroupSwapCFCMC, "CFCMC_GroupSwapProbability", &tracked.lambdaGroupSwap},
            std::tuple{Move::Types::GroupSwapCBCFCMC, "CFCMC_CBMC_GroupSwapProbability", &tracked.lambdaGroupSwapCB}};
        for (const auto& [move, keyword, histogram] : cfcmcPairGroupMoves)
        {
          if (tracked.mc_moves_probabilities.getProbability(move) != 0.0 && histogram->numberOfSamplePoints > 1uz)
          {
            throw std::runtime_error(std::format(
                "Error [TMMC, system {}, component {} ('{}')]: '{}' needs 'NumberOfLambdaBins' 1 under TMMC; move '{}' "
                "walks its lambda inside one macrostate of the N chain, biased by its own Wang-Landau factors, which "
                "the transition matrix cannot see (the acceptance of its endpoint crossing would stand in for the "
                "whole N -> N +/- 1 transition). Use a single lambda bin, or the CFCMC swap for an (N, lambda) "
                "chain.\n",
                i, trackedComponent, tracked.name, keyword, Move::moveNames[std::to_underlying(move)]));
          }
        }
        // The conventional Gibbs CFCMC transfers are the lambda crossings of a walk over (N, k) of the Gibbs lambda,
        // biased by its Wang-Landau factors; on a single bin they never cross. Neither is a step of the matrix.
        for (const auto& [move, keyword] :
             {std::pair{Move::Types::GibbsConventionalCFCMC, "GibbsConventionalCFCMCProbability"},
              std::pair{Move::Types::GibbsConventionalCBCFCMC, "GibbsConventionalCBCFCMCProbability"}})
        {
          if (tracked.mc_moves_probabilities.getProbability(move) != 0.0)
          {
            throw std::runtime_error(std::format(
                "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero under TMMC; the conventional Gibbs "
                "CFCMC move transfers molecules at the lambda crossings of a Wang-Landau biased walk the transition "
                "matrix cannot see. Use 'GibbsSwapCBMCProbability'.\n",
                i, trackedComponent, tracked.name, keyword));
          }
        }
        // The serial Gibbs CFCMC swaps share one fractional molecule between the boxes. A molecule enters a box only
        // while that box holds the fractional molecule, and leaves it only while the other box does, so a row of the
        // matrix estimates p(chi | N) times the acceptance, chi being the box that holds it. The walk over chi is
        // flattened by the Wang-Landau factors of the two lambda histograms, with a single bin as well, and the
        // flattened p(chi | N) has lost the ratio of the box volumes the physical one carries: ln Pi(N) came out
        // without it (System::serialGibbsCFCMCFitsTMMC).
        for (const auto& [move, keyword] :
             {std::pair{Move::Types::GibbsSwapCFCMC, "GibbsSwapCFCMCProbability"},
              std::pair{Move::Types::GibbsSwapCBCFCMC, "GibbsSwapCBCFCMCProbability"}})
        {
          if (tracked.mc_moves_probabilities.getProbability(move) != 0.0)
          {
            throw std::runtime_error(std::format(
                "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero under TMMC, at any "
                "'NumberOfLambdaBins'; move '{}' transfers molecules into the box that holds the shared fractional "
                "molecule only, and which box holds it is a Wang-Landau biased coordinate the transition matrix "
                "cannot see (ln Pi(N) would lose the ratio of the box volumes). Use 'GibbsSwapCBMCProbability'.\n",
                i, trackedComponent, tracked.name, keyword, Move::moveNames[std::to_underlying(move)]));
          }
        }
        // The bias of a Gibbs transfer is carried by one box of the pair (System::gibbsTransferTMMCBiasFactor), which
        // is the change of one function of the state for two boxes only: among three the pairs take the bias of
        // different boxes, and around a cycle of transfers the factors do not multiply to one.
        if (systems.size() > 2uz)
        {
          for (const auto& [move, keyword] :
               {std::pair{Move::Types::GibbsSwapCBMC, "GibbsSwapCBMCProbability"},
                std::pair{Move::Types::GibbsSwapMultiTrialCBMC, "GibbsSwapMultiTrialProbability"}})
          {
            if (tracked.mc_moves_probabilities.getProbability(move) != 0.0)
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero with {} systems; the transition-"
                  "matrix bias of a Gibbs transfer is that of one box of the pair, which satisfies detailed balance "
                  "between two boxes only. Use two systems.\n",
                  i, trackedComponent, tracked.name, keyword, systems.size()));
            }
          }
        }
        const bool lambdaChain = (tracked.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
                                  tracked.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0) &&
                                 tracked.lambdaGC.numberOfSamplePoints > 1uz;
        if (tmmcCombinePathways &&
            (!lambdaChain || tracked.mc_moves_probabilities.getProbability(Move::Types::SwapCBMC) <= 0.0))
          throw std::runtime_error(
              "[Input reader]: TMMCCombinePathways requires SwapProbability and a CFCMC swap on multiple lambda "
              "bins\n");
        // A fractional molecule that the chain does not walk (a Widom CFCMC move, a pinned lambda) on a chain over
        // N alone: its lambda is no coordinate of the matrix, so the energy differences of the N steps were
        // collected next to a fractional molecule at whatever coupling it had.
        if (!lambdaChain)
        {
          for (std::size_t componentId = 0; componentId < systems[i].components.size(); ++componentId)
          {
            const Component& component = systems[i].components[componentId];
            const bool walksLambda =
                (component.mc_moves_probabilities.getProbability(Move::Types::WidomCFCMC) != 0.0 ||
                 component.mc_moves_probabilities.getProbability(Move::Types::WidomCBCFCMC) != 0.0) &&
                component.lambdaGC.numberOfSamplePoints > 1uz;
            if (walksLambda || component.fixedLambdaBin.has_value())
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: a Widom CFCMC move ('CFCMC_WidomProbability', "
                  "'CFCMC_CBMC_WidomProbability') or a fixed lambda cannot be combined with a transition matrix over N "
                  "alone; the fractional molecule interacts at a lambda the matrix does not hold, and the "
                  "transition probabilities would be those next to a partly coupled molecule. Use 'WidomProbability', "
                  "or the CFCMC swap for an (N, lambda) chain.\n",
                  i, componentId, component.name));
            }
          }
        }
        const std::array integerSwapMoves{
            std::pair{Move::Types::Swap, "SwapConventionalProbability"},
            std::pair{Move::Types::SwapCBMC, "SwapProbability"},
            std::pair{Move::Types::SwapMultiTrialCBMC, "SwapMultiTrialProbability"},
            std::pair{Move::Types::PairSwap, "PairSwapConventionalProbability"},
            std::pair{Move::Types::PairSwapCBMC, "PairSwapProbability"},
            std::pair{Move::Types::PairSwapCFCMC, "CFCMC_PairSwapProbability"},
            std::pair{Move::Types::PairSwapCBCFCMC, "CFCMC_CBMC_PairSwapProbability"},
            std::pair{Move::Types::GroupSwap, "GroupSwapConventionalProbability"},
            std::pair{Move::Types::GroupSwapCBMC, "GroupSwapProbability"},
            std::pair{Move::Types::GroupSwapCFCMC, "CFCMC_GroupSwapProbability"},
            std::pair{Move::Types::GroupSwapCBCFCMC, "CFCMC_CBMC_GroupSwapProbability"},
            std::pair{Move::Types::GibbsSwapCBMC, "GibbsSwapCBMCProbability"},
            std::pair{Move::Types::GibbsSwapMultiTrialCBMC, "GibbsSwapMultiTrialProbability"},
            std::pair{Move::Types::GibbsSwapCFCMC, "GibbsSwapCFCMCProbability"},
            std::pair{Move::Types::GibbsSwapCBCFCMC, "GibbsSwapCBCFCMCProbability"},
            std::pair{Move::Types::GibbsConventionalCFCMC, "GibbsConventionalCFCMCProbability"},
            std::pair{Move::Types::GibbsConventionalCBCFCMC, "GibbsConventionalCBCFCMCProbability"}};
        for (const auto& [move, keyword] : integerSwapMoves)
        {
          // ParallelTMMC collects ordinary CBMC proposals on the decoupled slice separately.
          if (parallelTMMC && move == Move::Types::SwapCBMC) continue;
          if (lambdaChain && tracked.mc_moves_probabilities.getProbability(move) != 0.0)
          {
            throw std::runtime_error(std::format(
                "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero together with a CFCMC swap on "
                "{} lambda bins; move '{}' changes N with the chain's lambda unchanged, a (N, k) -> (N +/- 1, k) jump "
                "that "
                "the (N, lambda) transition matrix of the CFCMC swap cannot hold (its steps are the lambda hops "
                "and the endpoint crossings only). Use the CFCMC swap alone, or set 'NumberOfLambdaBins' to 1.\n",
                i, trackedComponent, tracked.name, keyword, tracked.lambdaGC.numberOfSamplePoints,
                Move::moveNames[std::to_underlying(move)]));
          }
        }
      }

      // A pair swap changes the count of both members of the pair by one, so it is the ordinary step of the matrix
      // whichever member is the TMMC component (System::pairSwapTMMCMember). The lower index of the two drives the
      // move. Driven by the partner of the TMMC component (a cation listed before the adsorbate), it was refused
      // here with the advice to put it on the TMMC component, where it is inert: such a pair could not be swapped.
      {
        const std::array pairSwapMoves{
            std::tuple{Move::Types::PairSwap, "PairSwapConventionalProbability", false, false},
            std::tuple{Move::Types::PairSwapCBMC, "PairSwapProbability", false, false},
            std::tuple{Move::Types::PairSwapCFCMC, "CFCMC_PairSwapProbability", true, false},
            std::tuple{Move::Types::PairSwapCBCFCMC, "CFCMC_CBMC_PairSwapProbability", true, true}};
        const bool lambdaChainOfTracked =
            trackedComponent < systems[i].components.size() &&
            (systems[i].components[trackedComponent].mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) >
                 0.0 ||
             systems[i].components[trackedComponent].mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) >
                 0.0) &&
            systems[i].components[trackedComponent].lambdaGC.numberOfSamplePoints > 1uz;
        for (std::size_t componentId = 0uz; componentId < systems[i].components.size(); ++componentId)
        {
          const Component& component = systems[i].components[componentId];
          if (!component.pairComponentId.has_value()) continue;
          const std::size_t partner = component.pairComponentId.value();
          if (partner >= systems[i].components.size() || partner == componentId) continue;
          if (componentId != trackedComponent && partner != trackedComponent) continue;
          const bool drives = componentId < partner;
          for (const auto& [move, keyword, fractional, configurationalBias] : pairSwapMoves)
          {
            if (component.mc_moves_probabilities.getProbability(move) == 0.0) continue;
            if (!drives)
            {
              // the lower index of a pair performs its swaps; on the other member the move does nothing
              if (systems[i].components[partner].mc_moves_probabilities.getProbability(move) != 0.0) continue;
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' is inert here; the pair swap is performed by "
                  "the member of the pair with the lower index, component {} ('{}'). Set '{}' on that component "
                  "(the transition matrix follows the count of '{}' whichever member drives the pair).\n",
                  i, componentId, component.name, keyword, partner, systems[i].components[partner].name, keyword,
                  systems[i].components[trackedComponent].name));
            }
            if (componentId == trackedComponent) continue;  // checked with the moves of the tracked component above
            if (lambdaChainOfTracked)
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero together with a CFCMC swap of "
                  "its partner '{}' on several lambda bins; the pair swap changes N with the chain's lambda "
                  "unchanged, a jump the (N, lambda) transition matrix cannot hold.\n",
                  i, componentId, component.name, keyword, systems[i].components[trackedComponent].name));
            }
            const auto& histogram = configurationalBias ? component.lambdaPairSwapCB : component.lambdaPairSwap;
            if (fractional && histogram.numberOfSamplePoints > 1uz)
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' needs 'NumberOfLambdaBins' 1 under TMMC (its "
                  "partner '{}' is the TMMC component); the move walks its lambda inside one macrostate of the N "
                  "chain, biased by its own Wang-Landau factors, which the transition matrix cannot see.\n",
                  i, componentId, component.name, keyword, systems[i].components[trackedComponent].name));
            }
          }
        }
      }

      // a group swap moves the macrostate by the number of tracked molecules in its group: only a group
      // that changes the tracked count by exactly its central molecule, or not at all, fits the
      // nearest-neighbor matrix (satellites of the tracked component would record N -> N +/- m as N -> N +/- 1)
      const std::array groupSwapMoves{std::pair{Move::Types::GroupSwap, "GroupSwapConventionalProbability"},
                                      std::pair{Move::Types::GroupSwapCBMC, "GroupSwapProbability"},
                                      std::pair{Move::Types::GroupSwapCFCMC, "CFCMC_GroupSwapProbability"},
                                      std::pair{Move::Types::GroupSwapCBCFCMC, "CFCMC_CBMC_GroupSwapProbability"}};
      for (std::size_t componentId = 0uz; componentId < systems[i].components.size(); ++componentId)
      {
        const Component& component = systems[i].components[componentId];
        for (const auto& [move, keyword] : groupSwapMoves)
        {
          if (component.mc_moves_probabilities.getProbability(move) != 0.0 &&
              !systems[i].groupSwapFitsTMMC(componentId, trackedComponent))
          {
            throw std::runtime_error(std::format(
                "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero; the group of move '{}' changes "
                "the number of molecules of the TMMC component '{}' by {} per move, which is incompatible with "
                "the current one-dimensional nearest-neighbor TMMC macrostate (only N -> N and N -> N +/- 1 "
                "transitions of that component are supported).\n",
                i, componentId, component.name, keyword, Move::moveNames[std::to_underlying(move)],
                systems[i].components[trackedComponent].name,
                systems[i].groupMoleculeCountChange(componentId, trackedComponent)));
          }
        }
      }
      // A group driven by another component that holds one molecule of the TMMC component steps the matrix through
      // that satellite (System::groupSwapTMMCMember), so what is asked of a group swap of the TMMC component itself
      // is asked of it too: on an (N, lambda) chain it is an integer jump the matrix cannot hold, and a CFCMC group
      // swap on several lambda bins walks inside one macrostate. Only the moves of the TMMC component were looked
      // at: such a move passed, its fractional molecules were made, and every one of its trials was refused.
      if (trackedComponent < systems[i].components.size())
      {
        const Component& tracked = systems[i].components[trackedComponent];
        const bool lambdaChainOfTracked =
            (tracked.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
             tracked.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0) &&
            tracked.lambdaGC.numberOfSamplePoints > 1uz;
        for (std::size_t componentId = 0uz; componentId < systems[i].components.size(); ++componentId)
        {
          if (componentId == trackedComponent) continue;  // checked with the moves of the tracked component above
          if (systems[i].groupMoleculeCountChange(componentId, trackedComponent) != 1uz) continue;
          const Component& component = systems[i].components[componentId];
          const std::array satelliteGroupSwapMoves{
              std::tuple{Move::Types::GroupSwap, "GroupSwapConventionalProbability", false, false},
              std::tuple{Move::Types::GroupSwapCBMC, "GroupSwapProbability", false, false},
              std::tuple{Move::Types::GroupSwapCFCMC, "CFCMC_GroupSwapProbability", true, false},
              std::tuple{Move::Types::GroupSwapCBCFCMC, "CFCMC_CBMC_GroupSwapProbability", true, true}};
          for (const auto& [move, keyword, fractional, configurationalBias] : satelliteGroupSwapMoves)
          {
            if (component.mc_moves_probabilities.getProbability(move) == 0.0) continue;
            if (lambdaChainOfTracked)
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' must be zero together with a CFCMC swap of "
                  "'{}' (a member of its group) on several lambda bins; the group swap changes N with the chain's "
                  "lambda unchanged, a jump the (N, lambda) transition matrix cannot hold.\n",
                  i, componentId, component.name, keyword, tracked.name));
            }
            const auto& histogram = configurationalBias ? component.lambdaGroupSwapCB : component.lambdaGroupSwap;
            if (fractional && histogram.numberOfSamplePoints > 1uz)
            {
              throw std::runtime_error(std::format(
                  "Error [TMMC, system {}, component {} ('{}')]: '{}' needs 'NumberOfLambdaBins' 1 under TMMC (its "
                  "group holds the TMMC component '{}'); the move walks its lambda inside one macrostate of the N "
                  "chain, biased by its own Wang-Landau factors, which the transition matrix cannot see.\n",
                  i, componentId, component.name, keyword, tracked.name));
            }
          }
        }
      }

      // check initial number of molecules is in the range of the TMMC macrostates: of the component whose count
      // is the macrostate (every adsorbate was held against the range, a co-adsorbate of a fixed number too)
      for (std::size_t j = 0uz; !restartFromBinary && !parallelTMMC && !systems[i].tmmc.joint && j < systems[i].components.size(); ++j)
      {
        if (j == systems[i].tmmcComponent())
        {
          // The molecules that are there, as for ParallelTMMC below, and not only the ones that
          // 'CreateNumberOfMolecules' asks for: those read from a 'RestartFileName' are not in that number, and a
          // restart outside the range passed this test (and one inside it with 'CreateNumberOfMolecules' 0 and a
          // range that starts above zero was refused).
          std::size_t numberOfMolecules = j < systems[i].numberOfIntegerMoleculesPerComponent.size()
                                              ? systems[i].numberOfIntegerMoleculesPerComponent[j]
                                              : systems[i].initialNumberOfMolecules[j];
          if (numberOfMolecules < systems[i].tmmc.minMacrostate || numberOfMolecules > systems[i].tmmc.maxMacrostate)
          {
            throw std::runtime_error(
                std::format("Error: the initial number of molecules ({}, from 'CreateNumberOfMolecules' or "
                            "'RestartFileName') needs to fit into the TMMC macrostate range ({}-{})\n",
                            numberOfMolecules, systems[i].tmmc.minMacrostate, systems[i].tmmc.maxMacrostate));
          }
        }
      }
    }
  }

  // Parallel thermodynamic integration: a single declared system is replicated by the driver into
  // one replica per lambda-bin (each replica running in its own thread)
  if (simulationType == SimulationType::ParallelThermodynamicIntegration)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelThermodynamicIntegration' requires exactly one declared system "
                      "(it is replicated internally into one replica per lambda-bin), {} systems were declared\n",
                      systems.size()));
    }

    std::size_t numberOfTIComponents{0};
    for (const Component& component : systems.front().components)
    {
      if (component.fixedLambdaBin.has_value())
      {
        ++numberOfTIComponents;
      }
    }
    if (numberOfTIComponents != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelThermodynamicIntegration' requires exactly one component marked "
                      "with '\"ThermodynamicIntegration\": true' (or 'LambdaBinIndex'), found {}\n",
                      numberOfTIComponents));
    }
  }

  // Parallel tempering: a single declared system is replicated by the driver into one replica per
  // temperature of the ladder (each replica running in its own thread)
  if (simulationType == SimulationType::ParallelTempering)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTempering' requires exactly one declared system "
                      "(it is replicated internally into one replica per temperature), {} systems were declared\n",
                      systems.size()));
    }
    if (parallelTemperingTemperatures.size() < 2 && soluteTemperingTemperatures.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTempering' requires a temperature ladder: give the system a key "
                      "'ExternalTemperatures' with a sorted list of at least two temperatures (or, for solute "
                      "tempering, 'SoluteTemperingComponent' and 'SoluteTemperingTemperatures')\n"));
    }
    if (!soluteTemperingComponent.empty())
    {
      const std::vector<Component>& components = systems.front().components;
      auto it = std::ranges::find_if(components, [this](const Component& component)
                                     { return component.name == soluteTemperingComponent; });
      if (it == components.end())
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'SoluteTemperingComponent' '{}' is not a declared component\n",
                        soluteTemperingComponent));
      }
      // the effective solute temperature can not be below the thermostat temperature (lambda <= 1)
      for (std::size_t k = 0; k < soluteTemperingTemperatures.size(); ++k)
      {
        const double T = parallelTemperingTemperatures.empty() ? systems.front().temperature
                                                               : parallelTemperingTemperatures[k];
        if (soluteTemperingTemperatures[k] < T)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'SoluteTemperingTemperatures'[{}] = {} K is below the thermostat "
                          "temperature {} K of that replica (the scaling lambda = T / T_eff must be <= 1)\n",
                          k, soluteTemperingTemperatures[k], T));
        }
      }
    }
  }

  // Replica-exchange molecular dynamics: a single declared system is replicated by the driver into one
  // replica per temperature (each integrated in its own thread); the cell and the molecule counts stay (the swap
  // exchanges configurations and momenta), and every replica is held at its temperature by its own thermostat.
  // Without one ('NVE') a replica keeps the energy it started with between the swaps: the canonical acceptance
  // rule and the rescaling of the momenta by sqrt(T_new / T_old) then exchange between trajectories that are at
  // no temperature of the ladder, and the replicas sample neither the microcanonical nor the canonical ensemble.
  if (simulationType == SimulationType::ParallelTemperingMolecularDynamics)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTemperingMolecularDynamics' requires exactly one declared system "
                      "(it is replicated internally into one replica per temperature), {} systems were declared\n",
                      systems.size()));
    }
    if (parallelTemperingTemperatures.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTemperingMolecularDynamics' requires a temperature ladder: give "
                      "the system a key 'ExternalTemperatures' with a sorted list of at least two temperatures\n"));
    }
    const MolecularDynamicsEnsemble ensemble = systems.front().molecularDynamicsEnsemble;
    if (ensemble != MolecularDynamicsEnsemble::NVT)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTemperingMolecularDynamics' needs the 'Ensemble' value 'NVT' (the "
                      "configuration swap keeps the cell and the number of molecules of every replica, and its "
                      "acceptance rule is that of replicas held at their temperatures by a thermostat), '{}' was "
                      "given\n",
                      molecularDynamicsEnsembleName(ensemble)));
    }
  }

  // The preset bias of the lambda of a component. Which lambda that is follows from the moves of the whole system, so
  // that the files are read when the systems are there.
  if (parsed_data.contains("Components"))
  {
    for (std::size_t componentId = 0; const auto& [_, item] : parsed_data["Components"].items())
    {
      if (item.contains("LambdaBiasFileName"))
      {
        const auto& value = item["LambdaBiasFileName"];
        if (value.is_array() && value.empty())
          throw std::runtime_error("[Input reader]: 'LambdaBiasFileName' needs at least one file, the list is empty\n");
        for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
        {
          // (a list has one entry per system, the last of which goes for the systems after it)
          readLambdaBias(systems[systemId], componentId,
                         value.is_array() ? value[std::min(systemId, value.size() - 1uz)] : value, inputDirectory);
        }
      }
      ++componentId;
    }
  }

  // The force-based estimator needs gradients of the full sampled potential, and the force along the free
  // displacement of each site.
  for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
  {
    if (!systems[systemId].propertyRadialDistributionFunction.has_value()) continue;
    if (const std::optional<std::string> reason = systems[systemId].forceBasedRDFUnsupportedReason())
      throw std::runtime_error(std::format("[Input reader]: system {}: {}\n", systemId, reason.value()));
  }

  // The full Ewald gradient pass includes direct polarization forces.
  if (simulationType == SimulationType::MolecularDynamics ||
      simulationType == SimulationType::ParallelTemperingMolecularDynamics)
  {
    const std::string driverName = simulationType == SimulationType::MolecularDynamics
                                       ? "MolecularDynamics"
                                       : "ParallelTemperingMolecularDynamics";
    for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
    {
      auto reject = [&](std::string_view feature)
      {
        throw std::runtime_error(std::format(
            "[Input reader]: '{}' does not support {} (system {}): the integrator evaluates no such forces; use a "
            "Monte Carlo simulation type\n",
            driverName, feature, systemId));
      };
      if (systems[systemId].hasExternalField) reject("an external field");

      // A CFCMC move needs its lambda walked, and these drivers make no such move during the dynamics: the
      // fractional molecule stayed at whatever lambda the initialization ended on, partly coupled for the whole
      // run, and no average of it is taken at lambda = 0. A lambda that is pinned is a state point of its own.
      for (const Component& component : systems[systemId].components)
      {
        if (component.fixedLambdaBin.has_value()) continue;
        for (const Move::Types move :
             {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC, Move::Types::WidomCFCMC, Move::Types::WidomCBCFCMC,
              Move::Types::GibbsSwapCFCMC, Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
              Move::Types::GibbsConventionalCBCFCMC, Move::Types::PairSwapCFCMC, Move::Types::PairSwapCBCFCMC,
              Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC})
        {
          if (component.mc_moves_probabilities.getProbability(move) != 0.0)
          {
            throw std::runtime_error(std::format(
                "[Input reader]: '{}' does not support the CFCMC move '{}' of component '{}' (system {}): the "
                "lambda of its fractional molecule is not walked during the dynamics. Use a Monte Carlo simulation "
                "type, or a fixed lambda ('ThermodynamicIntegration')\n",
                driverName, Move::moveNames[std::to_underlying(move)], component.name, systemId));
          }
        }
      }
    }
  }

  // (the drivers check it as well, for systems that are built in code)
  if (simulationType == SimulationType::ThermodynamicIntegration ||
      simulationType == SimulationType::ParallelThermodynamicIntegration)
  {
    System::requireWithoutLambdaMoves(systems, "Input reader");
  }

  // dcTST: a single declared system (replicated into independent replicas by the driver), a rigid
  // framework (the trajectories propagate the molecules only), a tagged component with molecules, and a
  // rigid or fully flexible tagged molecule (the reaction-bead velocity of a semi-flexible molecule is not
  // implemented)
  if (simulationType == SimulationType::DynamicallyCorrectedTST ||
      simulationType == SimulationType::DynamicallyCorrectedTSTFreeEnergy)
  {
    const bool freeEnergyDriver = simulationType == SimulationType::DynamicallyCorrectedTSTFreeEnergy;
    const char *driverName = freeEnergyDriver ? "DynamicallyCorrectedTSTFreeEnergy" : "DynamicallyCorrectedTST";
    const std::string &taggedName =
        freeEnergyDriver ? dctstFreeEnergySettings.taggedComponentName : dctstSettings.taggedComponentName;
    const std::size_t taggedComponent =
        freeEnergyDriver ? dctstFreeEnergySettings.taggedComponent : dctstSettings.taggedComponent;
    const std::optional<std::pair<std::size_t, std::size_t>> &cageOccupancies =
        freeEnergyDriver ? dctstFreeEnergySettings.cageOccupancies : dctstSettings.cageOccupancies;

    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}' requires exactly one declared system (it is "
                      "replicated internally into independent replicas), {} systems were declared\n",
                      driverName, systems.size()));
    }
    const System& system = systems.front();
    if (taggedName.empty())
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}' requires a 'dcTST' object in the system block\n", driverName));
    }
    try
    {
      DcTSTMoves::validateSystem(system, taggedComponent, driverName, !freeEnergyDriver);
    }
    catch (const std::runtime_error& error)
    {
      throw std::runtime_error(std::format("[Input reader]: {}", error.what()));
    }
    const Component& tagged = system.components[taggedComponent];
    if (system.numberOfMoleculesPerComponent[taggedComponent] == 0)
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}': the tagged component '{}' has no molecules; set "
                      "'CreateNumberOfMolecules'\n",
                      driverName, tagged.name));
    }
    if (tagged.startingBead >= tagged.atoms.size())
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}': 'StartingBead' {} of the tagged component '{}' is "
                      "out of range\n",
                      driverName, tagged.startingBead, tagged.name));
    }
    // the moves the drivers perform (the constructors hold programmatic construction to the same list); only the
    // three plain swaps were refused here, every other unsupported move by the constructor after the reader had
    // accepted the input
    try
    {
      DcTSTMoves::validate(system, taggedComponent, driverName,
                           freeEnergyDriver ? dctstFreeEnergySettings.reinsertionTaggedProbability
                                            : dctstSettings.reinsertionInPlaneProbability,
                           cageOccupancies.has_value());
    }
    catch (const std::runtime_error& error)
    {
      throw std::runtime_error(std::format("[Input reader]: {}", error.what()));
    }
    if (system.mc_moves_probabilities.getProbability(Move::Types::CrossLinkFormationScission) > 0.0)
      throw std::runtime_error(std::format("[Input reader]: '{}' does not support cross-links\n", driverName));
    if (!freeEnergyDriver && dctstSettings.trajectoryTermination == DcTSTSettings::TrajectoryTermination::Event &&
        !system.framework.has_value())
    {
      throw std::runtime_error(
          "[Input reader]: 'DynamicallyCorrectedTST' 'TrajectoryTermination': \"Event\" requires a framework (the "
          "cages are the unit cells of its lattice)\n");
    }
    if (cageOccupancies.has_value())
    {
      if (!system.framework.has_value())
      {
        throw std::runtime_error(
            std::format("[Input reader]: '{}' 'CageOccupancies' requires a framework (the cages are the "
                        "unit cells of its lattice)\n",
                        driverName));
      }
      // the occupancies count the molecules of the tagged component
      const std::size_t totalMolecules = system.numberOfMoleculesPerComponent[taggedComponent];
      if (cageOccupancies->first + cageOccupancies->second > totalMolecules)
      {
        throw std::runtime_error(
            std::format("[Input reader]: '{}' 'CageOccupancies' [{}, {}] requires at least {} "
                        "molecules of the tagged component, the system has {}\n",
                        driverName, cageOccupancies->first, cageOccupancies->second,
                        cageOccupancies->first + cageOccupancies->second, totalMolecules));
      }
    }
    if (!freeEnergyDriver && dctstSettings.freeEnergyInput.has_value() && dctstSettings.barrierProbability.has_value())
    {
      throw std::runtime_error(
          "[Input reader]: 'DynamicallyCorrectedTST': give either 'FreeEnergyInput' or 'BarrierProbability', not both\n");
    }

    // the replicas are the parallelism: each replica runs on its own thread with the serial (grid-based)
    // energy routines, the shared thread pool is not used
    threadingType = ThreadPool::ThreadingType::Serial;
  }

  // Spatial-decomposition MD: the force engine covers molecules in a periodic box (rigid, semi-flexible and
  // flexible; Lennard-Jones + Coulomb; bonded terms) in the NVE, NVT and NPT ensembles. Anything outside that
  // is refused here, naming the feature, rather than silently falling back to the O(N^2) code.
  if (simulationType == SimulationType::MolecularDynamicsSpatialDecomposition)
  {
    for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
    {
      const System& system = systems[systemId];
      auto reject = [&](std::string_view feature)
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'MolecularDynamicsSpatialDecomposition' does not support {} (system {}); "
                        "use 'SimulationType': 'MolecularDynamics' instead\n",
                        feature, systemId));
      };
      if ((system.framework || system.numberOfFrameworkAtoms > 0) && !system.usesMeshFramework())
        reject("a framework without BondDipoles or Ewald polarization");
      if (system.hasExternalField) reject("an external field");
      if (!system.crossLinks.empty()) reject("cross-link bonds");
      if (molecularDynamicsHasParticleExchange(system.molecularDynamicsEnsemble))
      {
        reject(std::format("the '{}' ensemble (particle exchange during the MD stages)",
                           molecularDynamicsEnsembleName(system.molecularDynamicsEnsemble)));
      }
      for (const Component& component : system.components)
      {
        if (component.hasFractionalMolecule)
        {
          reject(std::format("fractional (CFCMC) molecules (component '{}')", component.name));
        }
      }
      if (system.forceField.settings.useDualCutOff) reject("'UseDualCutOff'");
    }
  }

  // Hyper-parallel tempering: a single declared system is replicated by the driver into one replica
  // per (temperature, pressure) grid point (each replica running in its own thread)
  if (simulationType == SimulationType::HyperParallelTempering)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'HyperParallelTempering' requires exactly one declared system (it is "
                      "replicated internally into one replica per (temperature, pressure) grid point), {} systems "
                      "were declared\n",
                      systems.size()));
    }
    if (parallelTemperingTemperatures.empty() || parallelTemperingPressures.empty())
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'HyperParallelTempering' requires both ladders: give the system the keys "
                      "'ExternalTemperatures' and 'ExternalPressures' (sorted lists)\n"));
    }
    if (parallelTemperingTemperatures.size() * parallelTemperingPressures.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'HyperParallelTempering' requires at least two (temperature, pressure) grid "
                      "points\n"));
    }
  }

  // With 'ComputeBET' on a framework, leaving 'MacroStateMaximumNumberOfMolecules' out means 'auto': the
  // ceiling is placed by an occupancy scout once the system exists. This is settled here, ahead of the
  // checks of the macrostate range below: they are skipped for an automatic ceiling, and settled after
  // them they held the default ceiling of the transition matrix against the windows and the minimum.
  const bool hasFramework = !systems.empty() && systems.front().framework.has_value();
  if (tmmcTargetRelativeBETAreaError)
  {
    if (!computeBET || !hasFramework)
      throw std::runtime_error("[Input reader]: TMMCTargetRelativeBETAreaError requires ComputeBET and a framework");
    if (!tmmcTargetRelativeLoadingError && parallelTemperingTemperatures.size() > 1uz)
      throw std::runtime_error("[Input reader]: TMMC BET-only stopping requires one temperature");
  }
  if (computeBET && hasFramework &&
      (simulationType == SimulationType::ReweightedHistogram || simulationType == SimulationType::ParallelTMMC))
  {
    bool maxSpecified =
        !systems.empty() && parsed_data.contains("Systems") && parsed_data["Systems"].is_array() &&
        !parsed_data["Systems"].empty() && parsed_data["Systems"][0].contains("MacroStateMaximumNumberOfMolecules");
    // ParallelTMMC also takes the ceiling as 'MaxMacrostate', of the system or of the adsorbate that is counted
    // (configureComponentMacrostates). Only the long key was looked for here: a ceiling given by the short one
    // was taken as left out, the range became automatic and the number was never read.
    if (!maxSpecified && simulationType == SimulationType::ParallelTMMC && !systems.empty())
    {
      const auto givesCeiling = [](const auto& item)
      { return item.is_object() && item.contains("MaxMacrostate") && !jsonIsAuto(item["MaxMacrostate"]); };
      const std::size_t tracked = systems.front().tmmcComponent();
      maxSpecified =
          (parsed_data.contains("Systems") && parsed_data["Systems"].is_array() &&
           !parsed_data["Systems"].empty() && givesCeiling(parsed_data["Systems"][0])) ||
          (parsed_data.contains("Components") && parsed_data["Components"].is_array() &&
           tracked < parsed_data["Components"].size() && givesCeiling(parsed_data["Components"][tracked]));
    }
    if (!maxSpecified)
    {
      autoMacroStateMaximum = true;
    }
  }

  // ReweightedHistogram and ParallelTMMC count the molecules of one adsorbate. Extra-framework cations of a fixed
  // number may be declared next to it (before it too: the drivers and the BET set-up take the first adsorbate,
  // System::tmmcComponent); a second adsorbate, or a component whose number changes, may not.
  auto requireSingleCountedAdsorbate = [&](const System& system, std::string_view driver)
  {
    const std::size_t numberOfAdsorbates = static_cast<std::size_t>(std::ranges::count_if(
        system.components, [](const Component& component) { return component.type == Component::Type::Adsorbate; }));
    if (numberOfAdsorbates != 1uz)
    {
      throw std::runtime_error(
          std::format("[Input reader]: '{}' requires exactly one adsorbate component (the molecule count of a "
                      "single adsorbate is what is collected; cations of a fixed number may accompany it), {} "
                      "adsorbate components were declared among {} components\n",
                      driver, numberOfAdsorbates, system.components.size()));
    }
    const std::size_t adsorbateId = system.tmmcComponent();
    for (std::size_t componentId = 0uz; componentId < system.components.size(); ++componentId)
    {
      if (componentId != adsorbateId && system.components[componentId].swappable)
      {
        throw std::runtime_error(
            std::format("[Input reader]: '{}': component '{}' is inserted and deleted next to the adsorbate '{}'; "
                        "only the adsorbate may change its number of molecules\n",
                        driver, system.components[componentId].name, system.components[adsorbateId].name));
      }
    }
  };

  // Reweighted histogram: a single declared system is replicated by the driver into one replica per
  // (temperature, pressure) grid point and the collected (N, U) samples are combined by
  // multiple-histogram reweighting into a continuous isotherm surface
  if (simulationType == SimulationType::ReweightedHistogram)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ReweightedHistogram' requires exactly one declared system (it is "
                      "replicated internally into one replica per (temperature, pressure) grid point), {} systems "
                      "were declared\n",
                      systems.size()));
    }
    if (parallelTemperingTemperatures.empty())
    {
      if (computeBET && !systems.empty())
      {
        parallelTemperingTemperatures = {systems.front().temperature};
      }
      else
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'ReweightedHistogram' requires both ladders: give the system the keys "
                        "'ExternalTemperatures' and 'ExternalPressures' (sorted lists)\n"));
      }
    }
    if (parallelTemperingPressures.empty())
    {
      if (computeBET && !systems.empty() && systems.front().framework.has_value())
      {
        autoExternalPressures = true;
      }
      else
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'ReweightedHistogram' requires both ladders: give the system the keys "
                        "'ExternalTemperatures' and 'ExternalPressures' (sorted lists)\n"));
      }
    }
    if (whamNumberOfPressures && !autoExternalPressures)
      throw std::runtime_error("[Input reader]: WHAMNumberOfPressures requires automatic ExternalPressures");
    if (!autoExternalPressures &&
        parallelTemperingTemperatures.size() * parallelTemperingPressures.size() < 2)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ReweightedHistogram' requires at least two (temperature, pressure) grid "
                      "points\n"));
    }
    requireSingleCountedAdsorbate(systems.front(), "ReweightedHistogram");
    wham.validateTargets(computeBET, hasFramework, parallelTemperingTemperatures, reweightingTemperatures);
  }

  // Parallel TMMC: a single declared system is replicated by the driver into one walker per
  // (temperature, macrostate-window) pair; the collection matrices of the windows are summed
  // afterwards into the macrostate distribution over the full macrostate range
  if (simulationType == SimulationType::ParallelTMMC)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTMMC' requires exactly one declared system (it is replicated "
                      "internally into one walker per (temperature, window) pair), {} systems were declared\n",
                      systems.size()));
    }
    requireSingleCountedAdsorbate(systems.front(), "ParallelTMMC");
    // Both methods let the driver manage the bias. The matrix's useWangLandau
    // flag prevents a local update from overwriting pooled HybridTM weights.
    // Only the Wang-Landau driver path calls visitWangLandau.
    if (parsed_data.contains("Systems") && parsed_data["Systems"].is_array() && !parsed_data["Systems"].empty())
    {
      for (const auto& [keyword, imposed] : {std::pair{"MacroStateUseBias", true},
                                             std::pair{"MacroStateUseWangLandau", true},
                                             std::pair{"MacroStateRezeroAfterInitialization", false}})
      {
        const auto& value = parsed_data["Systems"][0];
        if (value.contains(keyword) && value[keyword].is_boolean() && value[keyword].get<bool>() != imposed)
        {
          throw std::runtime_error(
              std::format("[Input reader]: 'ParallelTMMC' runs with '{}' {}; remove the key (the driver explores "
                          "its windows with the selected bias method, fixes the bias in production and "
                          "restarts the statistics there)\n",
                          keyword, imposed));
        }
      }
    }
    System& system = systems.front();
    system.tmmc.doTMMC = true;
    configureComponentMacrostates(system, parsed_data, 0, restartFromBinary, true, autoMacroStateMaximum);
    system.tmmc.useTMBias = true;
    system.tmmc.useWangLandau = true;
    system.tmmc.rejectOutOfBound = true;
    system.tmmc.updateTMEvery = tmmcUpdateEvery;
    const Component& component = system.components[system.tmmcComponent()];
    const bool usesCFCMCSwap =
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0;
    if (usesCFCMCSwap && component.lambdaGC.numberOfSamplePoints > 1uz)
    {
      system.tmmc.numberOfLambdaBins = component.lambdaGC.numberOfSamplePoints;
    }
    if (system.tmmc.maxMacrostate <= system.tmmc.minMacrostate)
    {
      if (autoMacroStateMaximum)
      {
        // N_max is placed by a P0 occupancy scout after the system exists; skip the numeric check.
      }
      else
      {
        throw std::runtime_error(
            std::format("[Input reader]: 'ParallelTMMC' requires a macrostate range: give the system the keys "
                        "'MacroStateMinimumNumberOfMolecules' and 'MacroStateMaximumNumberOfMolecules' with "
                        "minimum < maximum\n"));
      }
    }
    const std::size_t numberOfMacrostates =
        autoMacroStateMaximum ? 0uz : system.tmmc.maxMacrostate - system.tmmc.minMacrostate + 1;
    if (tmmcSharedBias && !(tmmcAutomaticWindows && automaticEquilibration))
      throw std::runtime_error("[Input reader]: TMMCSharedBias requires automatic windows and equilibration\n");
    if (tmmcAutomaticWindows)
    {
      const auto temperatures = std::max(1uz, parallelTemperingTemperatures.size());
      const std::size_t perTemperature = tmmcNumberOfWalkers.value_or(numberOfThreads) / temperatures;
      if (tmmcNumberOfWalkers && (*tmmcNumberOfWalkers % temperatures || perTemperature % tmmcMinimumWalkersPerWindow))
        throw std::runtime_error("[Input reader]: TMMCNumberOfWalkers must give whole replica groups per temperature");
      tmmcNumberOfWindows = perTemperature / tmmcMinimumWalkersPerWindow;
      if (tmmcAutomaticWalkers) tmmcNumberOfWindows = std::max(1uz, tmmcNumberOfWindows);
      if (tmmcNumberOfWindows == 0uz)
        throw std::runtime_error(
            "[Input reader]: 'NumberOfThreads' or 'TMMCNumberOfWalkers' must allow TMMCMinimumWalkersPerWindow per temperature\n");
      if (!autoMacroStateMaximum) tmmcNumberOfWindows = std::min(tmmcNumberOfWindows, numberOfMacrostates - 1uz);
    }
    if (!autoMacroStateMaximum && tmmcNumberOfWindows > (numberOfMacrostates - 1))
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'NumberOfWindows' ({}) is too large for the macrostate range [{}, {}]; "
                      "every window must span at least two macrostates\n",
                      tmmcNumberOfWindows, system.tmmc.minMacrostate, system.tmmc.maxMacrostate));
    }
    // of the adsorbate: the cations are there from the start and are not part of the macrostate
    // (the molecules that are there, not only the ones 'CreateNumberOfMolecules' asks for: those read from a
    // 'RestartFileName' are not in that number, and passed)
    const std::size_t initialNumberOfMolecules =
        system.tmmcComponent() < system.numberOfIntegerMoleculesPerComponent.size()
            ? system.numberOfIntegerMoleculesPerComponent[system.tmmcComponent()]
            : 0uz;
    if (!restartFromBinary && initialNumberOfMolecules > system.tmmc.minMacrostate)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ParallelTMMC' fills every window from below by growing molecules; the "
                      "initial number of molecules ({}, from 'CreateNumberOfMolecules' or 'RestartFileName') must "
                      "not exceed 'MacroStateMinimumNumberOfMolecules' ({})\n",
                      initialNumberOfMolecules, system.tmmc.minMacrostate));
    }
  }

  // WHAM also tests loading stationarity for integer swaps. ParallelTMMC tests macrostate bias.
  if (automaticEquilibration && simulationType == SimulationType::MonteCarlo &&
      std::ranges::none_of(systems,
                           [](const System& system) { return system.largestLambdaWangLandauFactor().has_value(); }))
  {
    throw std::runtime_error(
        "[Input reader]: 'NumberOfEquilibrationCycles' 'auto' ends the equilibration when the lambda bias has "
        "converged, and no move of this input has one (CFCMC or CB/CFCMC); give a number of cycles\n");
  }

  for (std::size_t i = 0; i < systems.size(); ++i)
  {
    const auto& system = systems[i];
    if (system.forceField.phastMBD || system.forceField.phastMutualPolarization)
    {
      if (systems.size() != 1 ||
          (simulationType != SimulationType::MonteCarlo && simulationType != SimulationType::EnergyEvaluation))
        throw std::runtime_error(
            "[Input reader]: PHAST requires one fixed-cell MC or EnergyEvaluation system without "
            "MBX, mobile framework, direct polarization, force RDF, external fields or reactions. "
            "Mutual induction needs a host");
      system.validatePHASTConfiguration(simulationType != SimulationType::EnergyEvaluation, "[Input reader]");
    }
    if (!system.forceField.orientationRows.empty() &&
        (!system.usesMBX() ||
         (simulationType != SimulationType::MonteCarlo && simulationType != SimulationType::EnergyEvaluation)))
      throw std::runtime_error("Framework angular terms require MBX MonteCarlo or EnergyEvaluation");
    if (system.usesMBX() && simulationType == SimulationType::Minimization)
      system.validateMBXMinimization();
    else if (system.usesMBX() && simulationType != SimulationType::EnergyEvaluation)
      system.validateMBXMonteCarloConfiguration(simulationType == SimulationType::MonteCarloTransitionMatrix);
    // A classical box can initiate a Gibbs or tempering move on an MBX box, which need not be its neighbour.
    const bool hasMBXPartner = std::ranges::any_of(systems, [](const System& other) { return other.usesMBX(); });
    if (!hasMBXPartner || system.usesMBX()) continue;
    for (const auto move : crossSystemMoves)
    {
      if (system.mc_moves_probabilities.getProbability(move) > 0.0 ||
          std::ranges::any_of(system.components, [move](const Component& c)
                             { return c.mc_moves_probabilities.getProbability(move) > 0.0; }))
        throw std::runtime_error("Cross-system moves involving an MBX system are unsupported");
    }
  }

  if (simulationType == SimulationType::NLDFT)
  {
    if (systems.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'NLDFT' requires exactly one declared system, {} systems were declared\n",
                      systems.size()));
    }
    if (!systems.front().framework.has_value())
    {
      throw std::runtime_error(
          "[Input reader]: 'NLDFT' requires a framework (classical DFT needs an external field)\n");
    }
    if (systems.front().components.size() != 1)
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'NLDFT' requires exactly one adsorbate component (the probe), {} components "
                      "were declared\n",
                      systems.front().components.size()));
    }
  }

  if (computeBET && simulationType != SimulationType::ReweightedHistogram &&
      simulationType != SimulationType::ParallelTMMC)
  {
    throw std::runtime_error(
        std::format("[Input reader]: 'ComputeBET' extracts a BET area from a reweighted isotherm; "
                    "it is only valid with 'SimulationType': 'ReweightedHistogram' or 'ParallelTMMC'\n"));
  }
  if (computeBET)
  {
    if (systems.empty() || systems.front().components.empty())
    {
      throw std::runtime_error(
          "[Input reader]: 'ComputeBET' needs an adsorbate component with 'CrossSection', "
          "'LiquidVolume', and 'SaturationPressure'\n");
    }
    const Component& probe = systems.front().components[systems.front().tmmcComponent()];
    if (!probe.crossSection.has_value() || !(probe.crossSection.value() > 0.0))
    {
      throw std::runtime_error(
          std::format("[Input reader]: 'ComputeBET' requires component '{}' to set a positive 'CrossSection' [Å²]\n",
                      probe.name));
    }
    if (!probe.liquidVolume.has_value() || !(probe.liquidVolume.value() > 0.0))
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'ComputeBET' requires component '{}' to set a positive 'LiquidVolume' [Å³/molecule]\n",
          probe.name));
    }
    if (!probe.saturationPressure.has_value() || !(probe.saturationPressure.value() > 0.0))
    {
      throw std::runtime_error(std::format(
          "[Input reader]: 'ComputeBET' requires component '{}' to set a positive 'SaturationPressure' P0 [Pa]\n",
          probe.name));
    }
  }
  if (computeBET && hasFramework && !reweightingPressureRange.has_value() && !autoReweightingPressureRange)
  {
    autoReweightingPressureRange = true;
  }
  if ((autoExternalPressures || autoReweightingPressureRange || autoMacroStateMaximum) && !hasFramework)
  {
    throw std::runtime_error(
        std::format("[Input reader]: 'auto' nitrogen BET placement needs a framework (unit-cell volume "
                    "and a host for the Henry coefficient and P0 occupancy scout)\n"));
  }
}

const std::set<std::string, InputReader::InsensitiveCompare> InputReader::generalOptions = {
    "JointTMMCWalkers",
    "JointTMMCOverlap",
    "JointTMMCMaxWorkers",
    "JointTMMCAdaptiveWalkers",
    "JointTMMCReplicaExchange",
    "JointTMMCFugacityScales",
    "JointTMMCAxisBias",
    "JointTMMCCenterBias",
    "JointTMMCTrackCrossings",
    "JointTMMCStepsPerCycle",
    "SampleTMMCEvery",
    "WriteTMMCEvery",
    "UseTMMCBias",
    "SimulationType",
    "Units",
    "ForceField",
    "NumberOfLambdaBins",
    "RestartFromBinaryFile",
    "BinaryRestartFileName",
    "RandomSeed",
    "NumberOfProductionCycles",
    "NumberOfBlocks",
    "NumberOfPreInitializationCycles",
    "NumberOfInitializationCycles",
    "NumberOfEquilibrationCycles",
    "PrintEvery",
    "WriteRestartEvery",
    "PrintMoveStatistics",
    "MaximumNumberOfMinimizationSteps",
    "MaximumStepLength",
    "MaximumCellStepLength",
    "RMSGradientTolerance",
    "MaxGradientTolerance",
    "MinimizationConvergenceFactor",
    "MinimumEigenvalue",
    "ComputeElasticConstants",
    "ElasticEigenvalueTolerance",
    "ComputeNormalModes",
    "NormalModeMovies",
    "NormalModeMoviePeriods",
    "NormalModeMoviePointsPerPeriod",
    "NormalModeMovieAmplitude",
    "ComputePhononDispersion",
    "PhononDispersionPointsPerSegment",
    "PhononDispersionPath",
    "PhononUsePrimitiveCell",
    "ComputePhononDensityOfStates",
    "PhononDOSMesh",
    "PhononDOSNumberOfBins",
    "PhononDOSBroadening",
    "WriteBinaryRestartEvery",
    "RescaleWangLandauEvery",
    "LambdaExchangeEvery",
    "ParallelTemperingSwapEvery",
    "SampleReweightingEvery",
    "ReweightingTemperatures",
    "ReweightingPressureRange",
    "ReweightingNumberOfPressures",
    "WHAMNumberOfPressures",
    "WHAMAdaptivePressureLadder",
    "WHAMOptimizeLambda",
    "WHAMEOSRoot",
    "WHAMLambdaBiasMethod",
    "WHAMTargetRelativeLoadingError",
    "WHAMTargetRelativeBETAreaError",
    "WHAMMaximumProductionCycles",
    "WHAMTolerance",
    "WHAMIterations",
    "BETScoutMaximumCycles",
    "ComputeBET",
    "ComputeBTE",
    "NumberOfWindows",
    "TMMCUpdateEvery",
    "TMMCWangLandauTarget",
    "TMMCMinimumWalkersPerWindow",
    "TMMCNumberOfWalkers",
    "TMMCAdaptiveWalkers",
    "TMMCTraceFractionalMolecule",
    "TMMCFractionalIdentityExchangeFraction",
    "TMMCTargetRelativeLoadingError",
    "TMMCTargetRelativeBETAreaError",
    "TMMCMaximumProductionCycles",
    "TMMCMaximumEquilibrationCycles",
    "TMMCOptimizeLambda",
    "TMMCAdaptiveCeiling",
    "TMMCSharedBias",
    "TMMCBiasMethod",
    "TMMCEquilibrationLinkDrift",
    "TMMCEquilibrationWindowDrift",
    "TMMCEquilibrationBiasChange",
    "TMMCEOSRoot",
    "TMMCCombinePathways",
    "TMMCLocalFugacity",
    "TMMCLocalFugacityRefinement",
    "NumberOfOrientations",
    "UseGPU",
    "NLDFTUseElectrostatics",
    "NLDFTRelativePrecision",
    "NLDFTGridSize",
    "OptimizeMCMovesEvery",
    "ThreadingType",
    "NumberOfThreads",
    "VerletSkin",
    "PPPMMeshSpacing",
    "PPPMInterpolationOrder",
    "PairPrecision",
    "PruneSkin",
    "PairDevice",
    "CBMCDevice",
    "Resident",
    "ValidateForceEngine",
    "DomainGrid",
    "Components",
    "Systems"};

const std::set<std::string, InputReader::InsensitiveCompare> InputReader::systemOptions = []
{
  std::set<std::string, InputReader::InsensitiveCompare> options{"MinMacrostate",
                                                                 "MaxMacrostate",
                                                                 "ForceField",
                                                                 "OmitEwaldFourier",
                                                                 "ComputePolarization",
                                                                 "OmitInterPolarization",
                                                                 "UseEwaldGuestPolarization",
                                                                 "PolarizationModel",
                                                                 "PolarizationSolver",
                                                                 "PolarizationDamping",
                                                                 "PolarizationTolerance",
                                                                 "PolarizationMaximumIterations",
                                                                 "PHASTMutualPolarization",
                                                                 "PHASTMBD",
                                                                 "PHASTMBDDamping",
                                                                 "PHASTGPU",
                                                                 "ChargeMethod",
                                                                 "ModifiedShiftedForceBeta",
                                                                 "VolumeMoveProbability",
                                                                 "AnisotropicVolumeMoveProbability",
                                                                 "GibbsVolumeMoveProbability",
                                                                 "ParallelTemperingSwapProbability",
                                                                 "HybridMCProbability",
                                                                 "HybridMCMoveNumberOfSteps",
                                                                 "HybridMCUseForceEngine",
                                                                 "CrossLinkSwapProbability",
                                                                 "CrossLinkFormationProbability",
                                                                 "CrossLinkExchangeProbability",
                                                                 "CrossLinkBonds",
                                                                 "InitialCrossLinks",
                                                                 "Polymerization",
                                                                 "TranslationSmartMCAllProbability",
                                                                 "ForceBiasTranslationAllProbability",
                                                                 "RotationSmartMCAllProbability",
                                                                 "Type",
                                                                 "ExternalTemperature",
                                                                 "ExternalTemperatures",
                                                                 "SoluteTemperingComponent",
                                                                 "SoluteTemperingTemperatures",
                                                                 "ExternalPressures",
                                                                 "ExternalPressure",
                                                                 "ExternalPressureX",
                                                                 "ExternalPressureY",
                                                                 "ExternalPressureZ",
                                                                 "UseChargesFrom",
                                                                 "PACMANChargeType",
                                                                 "PACMANModel",
                                                                 "Framework",
                                                                 "FrameworkDefinition",
                                                                 "FrameworkType",
                                                                 "CellType",
                                                                 "MonoclinicAngleType",
                                                                 "Name",
                                                                 "FileName",
                                                                 "NumberOfUnitCells",
                                                                 "HeliumVoidFraction",
                                                                 "BoxLengths",
                                                                 "BoxAngles",
                                                                 "ExternalField",
                                                                 "PrintEnergyTerms",
                                                                 "WriteEnergyLog",
                                                                 "ComputeZeroLoadingHeatOfAdsorption",
                                                                 "UseEnergyBias",
                                                                 "EnergyBiasMode",
                                                                 "EnergyBiasSpacing",
                                                                 "EnergyBiasGridSize",
                                                                 "EnergyBiasOrientations",
                                                                 "EnergyBiasTempering",
                                                                 "EnergyBiasFloor",
                                                                 "EnergyBiasEnvelope",
                                                                 "EnergyBiasRebuildEvery",
                                                                 "EnergyBiasRebuildDrift",
                                                                 "ComputeEnergyHistogram",
                                                                 "SampleEnergyHistogramEvery",
                                                                 "WriteEnergyHistogramEvery",
                                                                 "NumberOfBinsEnergyHistogram",
                                                                 "LowerLimitEnergyHistogram",
                                                                 "UpperLimitEnergyHistogram",
                                                                 "ComputeNumberOfMoleculesHistogram",
                                                                 "SampleNumberOfMoleculesHistogramEvery",
                                                                 "WriteNumberOfMoleculesHistogramEvery",
                                                                 "LowerLimitNumberOfMoleculesHistogram",
                                                                 "UpperLimitNumberOfMoleculesHistogram",
                                                                 "ComputeElasticConstantsFromFluctuations",
                                                                 "ElasticConstantsSampleEvery",
                                                                 "ComputeRDF",
                                                                 "SampleRDFEvery",
                                                                 "WriteRDFEvery",
                                                                 "NumberOfBinsRDF",
                                                                 "UpperLimitRDF",
                                                                 "ComputeConventionalRDF",
                                                                 "SampleConventionalRDFEvery",
                                                                 "WriteConventionalRDFEvery",
                                                                 "NumberOfBinsConventionalRDF",
                                                                 "RangeConventionalRDF",
                                                                 "ComputeRadicalWaitingTimes",
                                                                 "WriteRadicalWaitingTimesEvery",
                                                                 "BinsPerDecadeRadicalWaitingTimes",
                                                                 "ComputePolymerChains",
                                                                 "SamplePolymerChainsEvery",
                                                                 "WritePolymerChainsEvery",
                                                                 "SamplingPolymerChains",
                                                                 "LagStepsPolymerChains",
                                                                 "ConversionBinsPolymerChains",
                                                                 "MinimumLengthPolymerChains",
                                                                 "MassWeightedPolymerChains",
                                                                 "ComputeMSD",
                                                                 "SampleMSDEvery",
                                                                 "WriteMSDEvery",
                                                                 "SampleNumberOfMoleculesEvolutionEvery",
                                                                 "WriteNumberOfMoleculesEvolutionEvery",
                                                                 "SampleVolumeEvolutionEvery",
                                                                 "WriteVolumeEvolutionEvery",
                                                                 "NumberOfBlockElementsMSD",
                                                                 "ComputeVACF",
                                                                 "SampleVACFEvery",
                                                                 "WriteVACFEvery",
                                                                 "NumberOfBuffersVACF",
                                                                 "BufferLengthVACF",
                                                                 "ComputeDensityGrid",
                                                                 "SampleDensityGridEvery",
                                                                 "WriteDensityGridEvery",
                                                                 "DensityGridSize",
                                                                 "DensityGridPseudoAtomsList",
                                                                 "DensityGridNormalization",
                                                                 "DensityGridBinning",
                                                                 "OutputPDBMovie",
                                                                 "SampleMovieEvery",
                                                                 "RestrictMoviePositionsToBox",
                                                                 "ComputeNumberOfMoleculesEvolution",
                                                                 "ComputeVolumeEvolution",
                                                                 "WriteLammpsData",
                                                                 "WriteLammpsDataEvery",
                                                                 "Ensemble",
                                                                 "ThermostatChainLength",
                                                                 "Thermostat",
                                                                 "LangevinFriction",
                                                                 "BarostatChainLength",
                                                                 "NumberOfRespaSteps",
                                                                 "NumberOfYoshidaSuzukiSteps",
                                                                 "TimeScaleParameterThermostat",
                                                                 "TimeScaleParameterBarostat",
                                                                 "BarostatCoupling",
                                                                 "TimeStep",
                                                                 "MacroStateUseBias",
                                                                 "MacroStateUseWangLandau",
                                                                 "MacroStateRezeroAfterInitialization",
                                                                 "MacroStateMinimumNumberOfMolecules",
                                                                 "MacroStateMaximumNumberOfMolecules",
                                                                 "RestartFileName",
                                                                 "ReactionCBMCProbability",
                                                                 "ReactionConventionalCFCMCProbability",
                                                                 "ReactionConventionalCBCFCMCProbability",
                                                                 "ReactionCFCMCProbability",
                                                                 "ReactionCBCFCMCProbability",
                                                                 "MaximumReactionLambdaChange",
                                                                 "MaximumReactionLambdaChangeProducts",
                                                                 "LambdaSwitchPoint",
                                                                 "Reactions",
                                                                 "ThermochemicalDatabase",
                                                                 "dcTST"};
  for (const std::string_view option : mbxSystemOptions()) options.emplace(option);
  return options;
}();

const std::set<std::string, InputReader::InsensitiveCompare> InputReader::componentOptions = {
    "MinMacrostate",
    "MaxMacrostate",
    "Name",
    "FileName",
    "Type",
    "MoleculeDefinition",
    "TranslationProbability",
    "RandomTranslationProbability",
    "TranslationSmartMCProbability",
    "ForceBiasTranslationProbability",
    "RotationSmartMCProbability",
    "TranslationRotationSmartMCProbability",
    "RotationProbability",
    "PivotProbability",
    "PivotRandomizationFraction",
    "PivotCBMCProbability",
    "PivotCBMCNumberOfTrialAngles",
    "PivotCBMCRandomizationFraction",
    "CrankshaftProbability",
    "CrankshaftRandomizationFraction",
    "CrankshaftMaxSegmentSize",
    "ReptationProbability",
    "ConcertedRotationProbability",
    "ConRotProbability",
    "ConcertedRotationRandomizationFraction",
    "BeadDisplacementProbability",
    "BeadFlipProbability",
    "BeadFlipRandomizationFraction",
    "DoubleBridgingProbability",
    "IntramolecularDoubleRebridgingProbability",
    "DoubleRebridgingProbability",
    "RandomRotationProbability",
    "ReinsertionProbability",
    "PartialReinsertionProbability",
    "IdentityChangeProbability",
    "IdentitySwitchProbability",
    "SwapConventionalProbability",
    "SwapProbability",
    "SwapMultiTrialProbability",
    "ReinsertionMultiTrialProbability",
    "FractionalReinsertionProbability",
    "FractionalIdentityExchangeProbability",
    "GibbsSwapMultiTrialProbability",
    "NumberOfTrialMolecules",
    "PairSwapConventionalProbability",
    "PairSwapProbability",
    "CFCMC_PairSwapProbability",
    "CFCMC_CBMC_PairSwapProbability",
    "PairComponent",
    "MaximumPairDistance",
    "GroupSwapConventionalProbability",
    "GroupSwapProbability",
    "CFCMC_GroupSwapProbability",
    "CFCMC_CBMC_GroupSwapProbability",
    "GroupComponents",
    "MaximumGroupDistance",
    "TetheredProtonHopProbability",
    "TetheredProtonHopSites",
    "CFCMC_SwapProbability",
    "CFCMC_CBMC_SwapProbability",
    "GibbsSwapCBMCProbability",
    "GibbsSwapCFCMCProbability",
    "GibbsSwapCBCFCMCProbability",
    "GibbsConventionalCFCMCProbability",
    "GibbsConventionalCBCFCMCProbability",
    "GibbsIdentityChangeProbability",
    "WidomProbability",
    "CFCMC_WidomProbability",
    "CFCMC_CBMC_WidomProbability",
    "UseEnergyBias",
    "CreateNumberOfMolecules",
    "StartingBead",
    "FugacityCoefficient",
    "IdealGasRosenbluthWeight",
    "IdealGasRosenbluthWeightTolerance",
    "ConstraintTolerance",
    "ConstraintMaximumIterations",
    "IdealGasEnergy",
    "CrossSection",
    "LiquidVolume",
    "SaturationPressure",
    "MolFraction",
    "ChemicalPotential",
    "IdentityChanges",
    "IdentitySwitches",
    "GibbsIdentityChanges",
    "ThermodynamicIntegration",
    "LambdaBinIndex",
    "LambdaBiasFileName",
    "BlockingPockets",
    "LnPartitionFunction",
    "ComputeMoleculeProperties",
    "SampleMoleculePropertiesEvery",
    "WriteMoleculePropertiesEvery",
    "NumberOfBinsMoleculeProperties",
    "BondRangeMoleculeProperties",
    "EndToEndRangeMoleculeProperties",
    "BinWidthEndToEndMoleculeProperties",
    "ComputeMoleculeShape",
    "SampleMoleculeShapeEvery",
    "WriteMoleculeShapeEvery",
    "NumberOfBinsMoleculeShape",
    "MassWeightedMoleculeShape",
    "RadiusOfGyrationRangeMoleculeShape",
    "BinWidthRadiusOfGyrationMoleculeShape",
    "ComputeMoleculeBackbone",
    "SampleMoleculeBackboneEvery",
    "WriteMoleculeBackboneEvery",
    "NumberOfWaveVectorsMoleculeBackbone",
    "LowerLimitWaveVectorMoleculeBackbone",
    "UpperLimitWaveVectorMoleculeBackbone",
    "ComputeEndToEndACF",
    "SampleEndToEndACFEvery",
    "WriteEndToEndACFEvery",
    "NumberOfBlockElementsEndToEndACF"};

const std::set<std::string, InputReader::InsensitiveCompare> InputReader::reactionOptions = {
    "Reactants",        "Products", "Move", "MaximumReactionLambdaChange", "MaximumReactionLambdaChangeProducts",
    "LambdaSwitchPoint"};

void InputReader::validateInput(const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data)
{
  for (auto& [key, _] : parsed_data.items())
  {
    if (!generalOptions.contains(key))
    {
      throw std::runtime_error(std::format("Error: Unknown input '{}'\n", key));
    }
  }

  if (parsed_data.contains("Systems"))
  {
    for (auto& [_, value] : parsed_data["Systems"].items())
    {
      for (auto& [key, _] : value.items())
      {
        if (!systemOptions.contains(key))
        {
          throw std::runtime_error(std::format("Error: Unknown system input '{}'\n", key));
        }
      }

      if (value.contains("Reactions") && value["Reactions"].is_array())
      {
        for (const auto& reactionItem : value["Reactions"])
        {
          for (auto& [key, _] : reactionItem.items())
          {
            if (!reactionOptions.contains(key))
            {
              throw std::runtime_error(std::format("Error: Unknown reaction input '{}'\n", key));
            }
          }
        }
      }
    }
  }

  if (parsed_data.contains("Components"))
  {
    for (auto& [_, value] : parsed_data["Components"].items())
    {
      for (auto& [key, _] : value.items())
      {
        if (!componentOptions.contains(key))
        {
          throw std::runtime_error(std::format("Error: Unknown component input '{}'\n", key));
        }
      }
    }
  }
}

void InputReader::parseUnits(const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data)
{
  // The unit system is global: it is set for every input, also back to the default, or a run after one in reduced
  // units (a second input read in the same process, the Python interface) kept the reduced units of the first.
  Units::System system = Units::System::RASPA;
  if (parsed_data.contains("Units"))
  {
    const std::string unitsString = parsed_data["Units"].is_string() ? parsed_data["Units"].get<std::string>() : "";
    if (caseInSensStringCompare(unitsString, "Reduced"))
    {
      system = Units::System::ReducedUnits;
    }
    else if (!caseInSensStringCompare(unitsString, "RASPA"))
    {
      throw std::runtime_error(std::format("[Input reader]: unknown 'Units' {}; use \"RASPA\" or \"Reduced\"\n",
                                           parsed_data["Units"].dump()));
    }
  }
  Units::setUnits(system);
}
