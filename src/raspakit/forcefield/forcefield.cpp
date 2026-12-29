module;

module forcefield;

import std;

import finite_value;

import archive;
import json;
import skelement;
import units;
import int3;
import double3;
import double4;
import double3x3;
import stringutils;
import pseudo_atom;
import vdwparameters;
import cmap_potential;
import potential_correction_vdw;
import potential_correction_pressure;
import simulationbox;
import json;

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

ForceField::ForceField(std::vector<PseudoAtom> pseudoAtoms, std::vector<VDWParameters> selfInteractions,
                       MixingRule mixingRule, double cutOffFrameworkVDW, double cutOffMoleculeVDW, double cutOffCoulomb,
                       bool shifted, bool applyTailCorrections, bool useCharge) noexcept(false)
    : data(pseudoAtoms.size() * pseudoAtoms.size(),
           VDWParameters(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None)),
      shiftPotentials(pseudoAtoms.size() * pseudoAtoms.size(), shifted),
      tailCorrections(pseudoAtoms.size() * pseudoAtoms.size(), applyTailCorrections),
      mixingRule(mixingRule),
      truncationMethod(shifted ? TruncationMethod::Shifted : TruncationMethod::Truncated),
      cutOffFrameworkVDW(cutOffFrameworkVDW),
      cutOffMoleculeVDW(cutOffMoleculeVDW),
      cutOffCoulomb(cutOffCoulomb),
      numberOfPseudoAtoms(pseudoAtoms.size()),
      pseudoAtoms(pseudoAtoms),
      useCharge(useCharge)
{
  // The cutoffs were given explicitly; do not let System::initializeAutomaticCutOff replace them
  // with box-derived values (the JSON reader likewise clears the automatic flags when a numeric
  // cutoff is specified instead of "auto").
  cutOffFrameworkVDWAutomatic = false;
  cutOffMoleculeVDWAutomatic = false;
  cutOffCoulombAutomatic = false;

  // a cut-off that is not positive is a division by zero in the shifts, tail corrections and Ewald tables
  for (const auto& [name, cutOff] : {std::pair{"framework-molecule van der Waals", cutOffFrameworkVDW},
                                     std::pair{"molecule-molecule van der Waals", cutOffMoleculeVDW},
                                     std::pair{"Coulomb", cutOffCoulomb}})
  {
    if (!isFiniteValue(cutOff) || !(cutOff > 0.0))
    {
      throw std::invalid_argument(std::format("[ForceField]: the {} cut-off must be positive (got {})\n", name, cutOff));
    }
  }

  //PseudoAtom unitPseudoAtom("unit", false, 1.0, 1.0, 0.0, 0, false);
  //this->pseudoAtoms.push_back(unitPseudoAtom);

  //VDWParameters unitVDWParameters(double4(1.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::LennardJones);
  //selfInteractions.push_back(unitVDWParameters);

  // (one self interaction per pseudo-atom at most: more of them were written past the end of the table)
  if (selfInteractions.size() > numberOfPseudoAtoms)
  {
    throw std::invalid_argument(std::format("[ForceField]: {} self interactions for {} pseudo-atoms\n",
                                            selfInteractions.size(), numberOfPseudoAtoms));
  }
  for (std::size_t i = 0; i < selfInteractions.size(); ++i)
  {
    data[i + i * numberOfPseudoAtoms] = selfInteractions[i];
  }

  applyMixingRule();
  preComputeDerivedParameters();
  preComputePotentialShift();
  preComputeTailCorrection();
  updateEwaldRealSpaceTable();
}

// The potentials with an epsilon (p0) and a sigma (p1): those the mixing rule mixes, and those of which a zero
// epsilon or sigma means no interaction ('mixTable', the binary interactions).
static bool isEpsilonSigmaForm(VDWParameters::Type type)
{
  return VDWParameters::isLennardJonesForm(type) || type == VDWParameters::Type::WeeksChandlerAndersen ||
         type == VDWParameters::Type::MM3 || type == VDWParameters::Type::FeynmannHibbs ||
         type == VDWParameters::Type::CFFEpsilonSigma;
}

ForceField::ForceField(std::string filePath)
{
  // Construct the path to the force field file
  std::filesystem::path forceFieldPathfile = std::filesystem::path(filePath);

  // Check if the file exists
  if (!std::filesystem::exists(forceFieldPathfile))
  {
    throw std::runtime_error(std::format("[Forcefield reader]: File {} does not exist.\n", filePath));
  }

  // Open the file
  std::ifstream forceFieldStream{forceFieldPathfile};
  if (!forceFieldStream)
  {
    throw std::runtime_error(std::format("[Forcefield reader]: File {} is empty.\n", filePath));
  }

  // Parse the JSON data
  nlohmann::basic_json<nlohmann::raspa_map> parsed_data{};
  try
  {
    parsed_data = nlohmann::json::parse(forceFieldStream);
  }
  catch (nlohmann::json::parse_error& ex)
  {
    throw std::runtime_error(
        std::format("[Forcefield reader]: Parse error of file {} at byte {}\n{}\n", filePath, ex.byte, ex.what()));
  }

  // validate input
  validateInput(parsed_data);

  // read pseudo atoms
  if (!parsed_data.contains("PseudoAtoms"))
  {
    throw std::runtime_error("[Forcefield reader]: No pseudo-atoms found [keyword 'PseudoAtoms' missing]\n");
  }

  numberOfPseudoAtoms = parsed_data["PseudoAtoms"].size();
  if (numberOfPseudoAtoms == 0)
  {
    throw std::runtime_error("[ReadPseudoAtoms]: key 'PseudoAtoms' empty]\n");
  }

  // Optional compact form. Expand into the normal table before mixing and
  // binary overrides, so both representations have exactly the same units.
  // (a copy: adding the key 'SelfInteractions' moves the entries of the ordered map)
  const auto compactSites = parsed_data.at("PseudoAtoms");
  for (const auto& [_, site] : compactSites.items())
  {
    if (!site.contains("selfInteraction")) continue;
    const std::string name = site.value("name", "");
    auto entry = site.at("selfInteraction");
    if (name.empty() || !entry.is_object() || !entry.contains("type") || !entry.contains("parameters") ||
        !entry.at("parameters").is_array() || entry.contains("name"))
      throw std::invalid_argument("selfInteraction requires type and parameters for pseudo-atom " + name);
    auto& entries = parsed_data["SelfInteractions"];
    for (const auto& [index, existing] : entries.items())
      if (existing.value("name", "") == name)
        throw std::invalid_argument("Duplicate selfInteraction for pseudo-atom " + name);
    entry["name"] = name;
    entries.push_back(std::move(entry));
  }
  pseudoAtoms.reserve(numberOfPseudoAtoms);
  for (const auto& [_, item] : parsed_data["PseudoAtoms"].items())
  {
    std::string jsonName = item.value("name", "");
    bool jsonFrameworkType = item.value("framework", false);
    std::int64_t oxidationState = item.value("oxidationState", 0);
    double jsonMass = item.value("mass", 0.0);
    std::string jsonElement = item.value("element", "C");
    double jsonCharge = item.value("charge", 0.0);
    declaredCharge.push_back(item.contains("charge"));
    declaredElement.push_back(item.contains("element") && PredefinedElements::atomicNumberData.contains(jsonElement));
    // ("polarizability", as everywhere else; the key read here was the misspelt "polarizibility" alone, so that the
    // polarizabilities of a force-field file were all zero. The misspelling is still read, for the files that
    // were written to it.)
    double jsonPolarizibility = item.value("polarizability", item.value("polarizibility", 0.0));
    bool jsonPrintToOutput = item.value("print_to_output", true);
    std::string jsonSource = item.value("source", "");

    std::size_t atomicNumber = PredefinedElements::atomicNumberData.contains(jsonElement)
                                   ? static_cast<std::size_t>(PredefinedElements::atomicNumberData.at(jsonElement))
                                   : 1;

    PseudoAtom pseudo_atom = PseudoAtom(jsonName, jsonFrameworkType, jsonMass, jsonCharge, jsonPolarizibility,
                                        atomicNumber, jsonPrintToOutput, jsonSource);
    pseudo_atom.oxidationState = oxidationState;

    pseudoAtoms.push_back(pseudo_atom);
  }

  // Read and set truncation methods
  bool shiftPotential = false;
  bool tailCorrection = false;
  {
    const std::string truncationString = parsed_data.value("TruncationMethod", "truncated");
    if (caseInSensStringCompare(truncationString, "truncated"))
    {
      truncationMethod = TruncationMethod::Truncated;
    }
    else if (caseInSensStringCompare(truncationString, "shifted"))
    {
      truncationMethod = TruncationMethod::Shifted;
      shiftPotential = true;
    }
    else if (caseInSensStringCompare(truncationString, "switched") ||
             caseInSensStringCompare(truncationString, "potential-switched"))
    {
      truncationMethod = TruncationMethod::Switched;
    }
    else if (caseInSensStringCompare(truncationString, "force-switched") ||
             caseInSensStringCompare(truncationString, "forceswitched"))
    {
      truncationMethod = TruncationMethod::ForceSwitched;
    }
    else
    {
      throw std::runtime_error(
          std::format("[ForceField reader]: unknown 'TruncationMethod' '{}' (use 'truncated', 'shifted', "
                      "'switched', or 'force-switched')\n",
                      truncationString));
    }
  }
  if (parsed_data.contains("SwitchingDistance"))
  {
    switchingDistance = parsed_data["SwitchingDistance"].get<double>();
    if (switchingDistance <= 0.0)
    {
      throw std::runtime_error("[ForceField reader]: 'SwitchingDistance' must be positive\n");
    }
  }
  tailCorrection = parsed_data.value("TailCorrections", false);

  if (parsed_data.contains("CMAPs"))
  {
    for (const auto& [_, item] : parsed_data["CMAPs"].items())
    {
      try
      {
        if (!item.is_object() || !item.contains("Name") || !item.contains("Resolution") || !item.contains("Energies"))
        {
          throw std::runtime_error("a CMAP map is an object with 'Name', 'Resolution' and 'Energies'");
        }
        const std::string name = item["Name"].get<std::string>();
        if (std::ranges::find(cmapMaps, name, &CMAPMap::name) != cmapMaps.end())
        {
          throw std::runtime_error(std::format("duplicate CMAP map '{}'", name));
        }
        std::vector<double> energies = item["Energies"].get<std::vector<double>>();
        for (double& energy : energies) energy *= Units::KelvinToEnergy;
        cmapMaps.emplace_back(name, item["Resolution"].get<std::size_t>(), std::move(energies));
      }
      catch (std::exception const& e)
      {
        throw std::runtime_error(std::format("[ForceField reader]: error in 'CMAPs': {}\n", e.what()));
      }
    }
  }

  // a pair without self interactions or a mixing rule has no interaction until a binary interaction sets one
  data.resize(numberOfPseudoAtoms * numberOfPseudoAtoms,
              VDWParameters(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None));
  shiftPotentials.resize(numberOfPseudoAtoms * numberOfPseudoAtoms, shiftPotential);
  tailCorrections.resize(numberOfPseudoAtoms * numberOfPseudoAtoms, tailCorrection);

  declaredVDW.assign(data.size(), false);
  // Read self-interactions (the 1-4 self interactions are applied after all regular ones: the 1-4 table starts as
  // a copy of the regular table)
  std::vector<std::pair<std::size_t, VDWParameters>> selfInteractions14{};
  for (const auto& [_, item] : parsed_data["SelfInteractions"].items())
  {
    std::string jsonName = item.value("name", "");
    std::string jsonType = item.value("type", "lennard-jones");
    std::string jsonSource = item.value("source", "");

    std::vector<double> scannedJsonParameters;
    try
    {
      scannedJsonParameters = item.value("parameters", std::vector<double>{});
    }
    catch (const nlohmann::json::exception& ex)
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldSelfInteractions]: parameters {} must be array of numbers \n{}\n",
                      item["parameters"].dump(), ex.what()));
    }

    std::optional<std::size_t> index = ForceField::findPseudoAtom(jsonName);
    if (!index.has_value())
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define\n", jsonName));
    }

    VDWParameters::Type type = VDWParameters::stringToEnum(jsonType);

    try
    {
      data[index.value() * numberOfPseudoAtoms + index.value()] = VDWParameters(type, scannedJsonParameters);
      declaredVDW[*index * numberOfPseudoAtoms + *index] = true;
    }
    catch (const std::exception& ex)
    {
      throw std::runtime_error(std::format("[ReadForceFieldSelfInteractions]: incorrect vdw parameters {}\n{}\n",
                                           item["parameters"].dump(), ex.what()));
    }

    // the separate parameters of the 1-4 pairs of this pseudo-atom (the same functional form)
    if (item.contains("parameters14"))
    {
      std::vector<double> scannedJsonParameters14;
      try
      {
        scannedJsonParameters14 = item["parameters14"].get<std::vector<double>>();
        selfInteractions14.emplace_back(index.value(), VDWParameters(type, scannedJsonParameters14));
      }
      catch (const std::exception& ex)
      {
        throw std::runtime_error(
            std::format("[ReadForceFieldSelfInteractions]: incorrect 1-4 vdw parameters {} of '{}'\n{}\n",
                        item["parameters14"].dump(), jsonName, ex.what()));
      }
    }
  }

  for (const auto& [index, parameters] : selfInteractions14) setPair14SelfInteraction(index, parameters);

  // Set mixing rule and cut-off values; an unknown rule is an error (it was ignored, leaving Lorentz-Berthelot)
  if (parsed_data.contains("MixingRule"))
  {
    const std::string rule = parsed_data["MixingRule"].is_string() ? parsed_data["MixingRule"].get<std::string>() : "";
    if (caseInSensStringCompare(rule, "Lorentz-Berthelot"))
    {
      mixingRule = MixingRule::Lorentz_Berthelot;
    }
    else if (caseInSensStringCompare(rule, "Jorgensen"))
    {
      mixingRule = MixingRule::Jorgensen;
    }
    else if (caseInSensStringCompare(rule, "SixthPower") || caseInSensStringCompare(rule, "Waldman-Hagler"))
    {
      mixingRule = MixingRule::SixthPower;
    }
    else
    {
      throw std::runtime_error(
          std::format("[Forcefield reader]: unknown 'MixingRule' {}; use \"Lorentz-Berthelot\", \"Jorgensen\" or "
                      "\"SixthPower\"\n",
                      parsed_data["MixingRule"].dump()));
    }
  }

  // Apply mixing rule and precompute potentials
  applyMixingRule();

  // Distinguish a deliberate zero (including zero LJ) from an unmixed pair.
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
    for (std::size_t j = i + 1; j < numberOfPseudoAtoms; ++j)
    {
      if (!declaredVDW[i * numberOfPseudoAtoms + i] || !declaredVDW[j * numberOfPseudoAtoms + j]) continue;
      if ((*this)(i, j).type != VDWParameters::Type::None || (*this)[i].type == VDWParameters::Type::None ||
          (*this)[j].type == VDWParameters::Type::None)
        declaredVDW[i * numberOfPseudoAtoms + j] = declaredVDW[j * numberOfPseudoAtoms + i] = true;
    }

  // Read binary interactions
  // The 1-4 pairs that the mixing gave an interaction (see 'explicit14' below). The pairs that were mixed at all
  // were taken, the pairs with a pseudo-atom of no interaction among them: with 1-4 parameters for A and a B of
  // type "none" (or of a zero epsilon), a binary interaction A-B kept the mixed 1-4 pair, which is none, and the
  // 1-4 pairs of A and B had no van der Waals interaction although the item gives one.
  std::vector<bool> mixedVDW14(numberOfPseudoAtoms * numberOfPseudoAtoms, false);
  for (std::size_t k = 0; k < std::min(mixedVDW14.size(), data14.size()); ++k)
    mixedVDW14[k] = data14[k].type != VDWParameters::Type::None;
  // A pair of a zero epsilon or sigma has no interaction, as a pseudo-atom of one has ('mixTable'), for every form
  // with an epsilon and a sigma: the whole entry of no interaction, with a sigma of one. Only the Lennard-Jones
  // forms were taken, and only their type was changed: an MM3 or Feynman-Hibbs pair switched off with [0.0, 0.0]
  // kept its type and its sigma of zero, which the kernels, the tail corrections and the soft-core form divide by
  // (NaN forces and Hessians at every distance).
  const auto withoutInteractionIfZero = [](VDWParameters interaction)
  {
    if (isEpsilonSigmaForm(interaction.type) && (interaction.parameters.x == 0.0 || interaction.parameters.y == 0.0))
    {
      return VDWParameters(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None);
    }
    return interaction;
  };
  for (const auto& [_, item] : parsed_data["BinaryInteractions"].items())
  {
    std::string jsonType = item.value("type", "lennard-jones");
    std::string jsonSource = item.value("source", "");

    std::vector<std::string> scannedJsonParameterNames;
    try
    {
      scannedJsonParameterNames = item.value("names", std::vector<std::string>{});
    }
    catch (const nlohmann::json::exception& ex)
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldBinaryInteractions]: names {} must be array of two strings \n{}\n",
                      item["names"].dump(), ex.what()));
    }

    if (scannedJsonParameterNames.size() != 2)
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldBinaryInteractions]: incorrect number of strings {}\n", item["names"].dump()));
    }

    std::optional<std::size_t> indexA = ForceField::findPseudoAtom(scannedJsonParameterNames[0]);
    if (!indexA.has_value())
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define'\n",
                      scannedJsonParameterNames[0]));
    }
    std::optional<std::size_t> indexB = ForceField::findPseudoAtom(scannedJsonParameterNames[1]);
    if (!indexB.has_value())
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldSelfInteractions]: unknown pseudo-atom '{}', please define'\n",
                      scannedJsonParameterNames[1]));
    }

    std::vector<double> scannedJsonParameters;
    try
    {
      scannedJsonParameters = item.value("parameters", std::vector<double>{});
    }
    catch (const nlohmann::json::exception& ex)
    {
      throw std::runtime_error(
          std::format("[ReadForceFieldBinaryInteractions]: parameters {} must be array of numbers \n{}\n",
                      item["parameters"].dump(), ex.what()));
    }

    VDWParameters::Type type = VDWParameters::stringToEnum(jsonType);

    try
    {
      if (!item.contains("parameters") && !item.contains("parameters14") && type != VDWParameters::Type::None)
        throw std::runtime_error("BinaryInteractions requires parameters or parameters14");
      if (item.contains("parameters") || (type == VDWParameters::Type::None && !item.contains("parameters14")))
      {
        // a pair of a zero epsilon or sigma has no interaction, as a pseudo-atom of one has (mixTable): an override
        // [0.0, 0.0] between two interacting atoms stayed Lennard-Jones with a sigma of zero (1 / sigma^2 in the
        // kernels)
        const VDWParameters binaryInteraction = withoutInteractionIfZero(VDWParameters(type, scannedJsonParameters));
        declaredVDW[*indexA * numberOfPseudoAtoms + *indexB] = true;
        declaredVDW[*indexB * numberOfPseudoAtoms + *indexA] = true;
        data[indexA.value() * numberOfPseudoAtoms + indexB.value()] = binaryInteraction;
        data[indexB.value() * numberOfPseudoAtoms + indexA.value()] = binaryInteraction;
        // the 1-4 table was mixed from the regular pairs: an override of the regular pair is also the 1-4 pair,
        // unless the item gives 'parameters14' of its own or one of the pseudo-atoms has explicit 1-4 parameters
        // (then the mixed 1-4 pair was meant). A pair with a pseudo-atom without a self interaction was not mixed,
        // and one with a pseudo-atom of no interaction was mixed to none: its 1-4 pair would be left without an
        // interaction.
        const bool explicit14 =
            mixedVDW14[*indexA * numberOfPseudoAtoms + *indexB] &&
            std::ranges::any_of(selfInteractions14, [&](const auto& self)
                                { return self.first == indexA.value() || self.first == indexB.value(); });
        if (!data14.empty() && !item.contains("parameters14") && !explicit14)
        {
          data14[indexA.value() * numberOfPseudoAtoms + indexB.value()] = binaryInteraction;
          data14[indexB.value() * numberOfPseudoAtoms + indexA.value()] = binaryInteraction;
        }
      }
    }
    catch (const std::exception& ex)
    {
      throw std::runtime_error(std::format("[ReadForceFieldBinaryInteractions]: incorrect vdw parameters {}\n{}\n",
                                           item.contains("parameters") ? item["parameters"].dump() : "[]", ex.what()));
    }

    // the separate parameters of the 1-4 pairs of these two pseudo-atoms
    if (item.contains("parameters14"))
    {
      try
      {
        // (as for 'parameters': a 1-4 pair of a zero epsilon or sigma has no interaction)
        const VDWParameters binaryInteraction14 =
            withoutInteractionIfZero(VDWParameters(type, item["parameters14"].get<std::vector<double>>()));
        ensurePair14Table();
        data14[indexA.value() * numberOfPseudoAtoms + indexB.value()] = binaryInteraction14;
        data14[indexB.value() * numberOfPseudoAtoms + indexA.value()] = binaryInteraction14;
      }
      catch (const std::exception& ex)
      {
        throw std::runtime_error(
            std::format("[ReadForceFieldBinaryInteractions]: incorrect 1-4 vdw parameters {}\n{}\n",
                        item["parameters14"].dump(), ex.what()));
      }
    }
  }

  // Anisotropic terms belong to the whole trial molecule. Do not put
  // them in the radial pair table or in the classical CBMC weights.
  for (bool angular : {true, false})
  {
    const char* key = angular ? "FrameworkMoleculeAngularMorse" : "FrameworkMoleculeOrientation";
    if (!parsed_data.contains(key)) continue;
    const auto& section = parsed_data.at(key);
    if (!section.is_object()) throw std::runtime_error(std::format("{} requires an object", key));
    for (const auto& [field, ignored] : section.items())
      if (field != "Enabled" && field != "Terms")
        throw std::runtime_error(std::format("{} unknown field {}", key, field));
    if (!section.value("Enabled", true)) continue;
    const auto& terms = section.at("Terms");
    if (!terms.is_array() || terms.empty()) throw std::runtime_error(std::format("{} needs Terms", key));
    for (const auto& item : terms)
    {
      if (!item.is_object()) throw std::runtime_error(std::format("{} term must be an object", key));
      const auto& names = item.at("names");
      const auto& params = item.at("parameters");
      const bool inlineSwitched11 = angular && params.size() == 11;
      const bool inlineSwitched14 = angular && params.size() == 14;
      const bool inlineShift = angular && (params.size() == 13 || inlineSwitched14);
      if (!names.is_array() || names.size() != 3 || !params.is_array() ||
          (angular ? (params.size() != 10 && !inlineSwitched11 && !inlineShift) : params.size() != 5))
        throw std::runtime_error(std::format("Invalid {} row", key));
      auto type = [&](std::size_t i)
      {
        const auto name = names.at(i).get<std::string>();
        auto found = findPseudoAtom(name);
        if (!found) throw std::runtime_error(std::format("{} unknown type {}", key, name));
        return *found;
      };
      OrientationRow row{type(0), type(1), type(2), angular, {}};
      auto& p = row.p;
      const std::size_t inlineCount = inlineSwitched14 ? 13uz : params.size();
      for (std::size_t i = 0; i < inlineCount; ++i)
      {
        if (!params.at(i).is_number()) throw std::runtime_error("Non-numeric orientation parameter");
        p[i] = params.at(i).get<double>();
        if (!isFiniteValue(p[i])) throw std::runtime_error("Nonfinite orientation parameter");
      }
      if (inlineSwitched14)
      {
        if (!params.at(13).is_number()) throw std::runtime_error("Non-numeric orientation parameter");
        row.switchOn = params.at(13).get<double>();
        if (!isFiniteValue(row.switchOn)) throw std::runtime_error("Nonfinite orientation parameter");
      }
      else if (inlineSwitched11)
      {
        row.switchOn = std::exchange(p[10], 0.0);
      }
      if (item.contains("SwitchOn"))
      {
        if (!angular) throw std::runtime_error("SwitchOn is only supported on angular Morse terms");
        if (inlineSwitched11 || inlineSwitched14)
          throw std::runtime_error("Do not combine SwitchOn with an 11- or 14-parameter angular Morse row");
        if (!item.at("SwitchOn").is_number()) throw std::runtime_error("Non-numeric angular Morse SwitchOn");
        row.switchOn = item.at("SwitchOn").get<double>();
        if (!isFiniteValue(row.switchOn)) throw std::runtime_error("Nonfinite angular Morse SwitchOn");
      }
      if (inlineSwitched11 || inlineSwitched14 || item.contains("SwitchOn"))
      {
        if (!(row.switchOn > 0.0 && row.switchOn < p[9]))
          throw std::runtime_error("Angular Morse switch radius must be positive and below the cutoff");
      }
      const bool namedShift = item.contains("ShiftParameters");
      if (namedShift)
      {
        if (!angular) throw std::runtime_error("ShiftParameters is only supported on angular Morse terms");
        if (inlineShift)
          throw std::runtime_error("Do not combine ShiftParameters with a 13- or 14-parameter angular Morse row");
        const auto& shiftParams = item.at("ShiftParameters");
        if (!shiftParams.is_array() || shiftParams.size() != 3)
          throw std::runtime_error("ShiftParameters requires [dr0, centerCos, widthCos]");
        for (std::size_t i = 0; i < 3; ++i)
        {
          if (!shiftParams.at(i).is_number()) throw std::runtime_error("Non-numeric orientation parameter");
          p[10 + i] = shiftParams.at(i).get<double>();
          if (!isFiniteValue(p[10 + i])) throw std::runtime_error("Nonfinite orientation parameter");
        }
      }
      // If supplied, the optional shift only changes the angular Morse radius.
      const bool hasShift = inlineShift || namedShift;
      if (item.contains("AngleDependentR0"))
      {
        if (!angular) throw std::runtime_error("AngleDependentR0 is only supported on angular Morse terms");
        if (!item.at("AngleDependentR0").is_boolean()) throw std::runtime_error("AngleDependentR0 must be a boolean");
      }
      const bool useShift = item.value("AngleDependentR0", hasShift);
      if (useShift && !hasShift)
        throw std::runtime_error("AngleDependentR0 requires dr0 [A], center cosine and width in cosine");
      if (hasShift)
      {
        if (!(std::abs(p[11]) <= 1 && p[12] > 0 && isFiniteValue(1.0 / p[12]) && p[2] + p[10] > 0 &&
              p[2] + p[10] < p[9] && p[2] < p[9]))
          throw std::runtime_error("Invalid angular Morse shift, cosine center or width");
        if (!useShift || p[10] == 0) p[10] = p[11] = p[12] = 0.0;
      }
      if (row.center == row.terminal ||
          (angular ? !(p[0] >= 0 && p[1] > 0 && p[2] > 0 && p[3] >= 0 && std::abs(p[4]) <= 1 && p[6] >= 0 &&
                       p[7] >= 0 && p[8] >= 0 && p[9] > 0)
                   : !(p[0] > 0 && p[1] > 0 && p[4] > 0)))
        throw std::runtime_error(std::format("{} invalid type, length or shape", key));
      p[angular ? 0 : 2] *= Units::KelvinToEnergy;
      p[angular ? 5 : 3] *= Units::KelvinToEnergy;
      for (const auto& prev : orientationRows)
        if (prev.host == row.host && prev.center == row.center && prev.terminal == row.terminal &&
            prev.angular == angular && (angular || (prev.p[0] == p[0] && prev.p[1] == p[1])))
          throw std::runtime_error(std::format("Duplicate {} basis for {}", key, names.dump()));
      orientationRows.push_back(row);
    }
  }

  const std::string chargeMethodString = parsed_data.value("ChargeMethod", "Ewald");
  if (caseInSensStringCompare(chargeMethodString, "None"))
  {
    chargeMethod = ChargeMethod::Ewald;
    useCharge = false;
  }
  else
  {
    chargeMethod = chargeMethodFromString(chargeMethodString);
    useCharge = true;
  }

  if (parsed_data.contains("ModifiedShiftedForceBeta"))
  {
    modifiedShiftedForceBeta = parsed_data["ModifiedShiftedForceBeta"].get<double>();
    if (modifiedShiftedForceBeta <= 0.0)
    {
      throw std::runtime_error("[ForceField]: ModifiedShiftedForceBeta must be positive\n");
    }
  }

  if (parsed_data.contains("EwaldPrecision"))
  {
    if (parsed_data["EwaldPrecision"].is_string())
    {
      std::string ewaldPrecisionString = parsed_data["EwaldPrecision"].get<std::string>();

      if (caseInSensStringCompare(ewaldPrecisionString, "High"))
      {
        EwaldPrecision = 1e-8;
        automaticEwald = true;
      }
      else if (caseInSensStringCompare(ewaldPrecisionString, "Medium"))
      {
        EwaldPrecision = 1e-6;
        automaticEwald = true;
      }
      else if (caseInSensStringCompare(ewaldPrecisionString, "Low"))
      {
        EwaldPrecision = 1e-4;
        automaticEwald = true;
      }
      else
      {
        throw std::runtime_error(std::format(
            "[Forcefield reader]: unknown 'EwaldPrecision' '{}'; use \"High\", \"Medium\", \"Low\" or a number\n",
            ewaldPrecisionString));
      }
    }
    else if (parsed_data["EwaldPrecision"].is_number())
    {
      EwaldPrecision = parsed_data["EwaldPrecision"].get<double>();
      automaticEwald = true;
    }
    else
    {
      // (a value of another type, true or a list for one, was passed over and the default precision used)
      throw std::runtime_error(std::format(
          "[ForceField reader]: key 'EwaldPrecision', value {} should be \"High\", \"Medium\", \"Low\" or a number\n",
          parsed_data["EwaldPrecision"].dump()));
    }
  }

  if (parsed_data.contains("EwaldParameters"))
  {
    if (parsed_data["EwaldParameters"].is_array())
    {
      if (parsed_data["EwaldParameters"].size() != 4)
      {
        throw std::runtime_error(
            std::format("[ForceField reader]: key '{}', value {} should be array of one floating point number and 3 "
                        "integer numbers\n",
                        "EwaldParameters", parsed_data["EwaldParameters"].dump()));
      }
      double alpha;
      int3 value{};
      try
      {
        alpha = parsed_data["EwaldParameters"][0].template get<double>();
        value.x = parsed_data["EwaldParameters"][1].template get<std::int32_t>();
        value.y = parsed_data["EwaldParameters"][2].template get<std::int32_t>();
        value.z = parsed_data["EwaldParameters"][3].template get<std::int32_t>();
      }
      catch (nlohmann::json::exception& ex)
      {
        throw std::runtime_error(
            std::format("[ForceField reader]: key '{}', value {} should be array of one floating point number and 3 "
                        "integer numbers\n",
                        "EwaldParameters", parsed_data["EwaldParameters"].dump()));
      }

      // (a negative number of wave vectors wrapped to a huge loop count, and an alpha of zero made the
      // reciprocal-space prefactor infinite)
      // An alpha of zero is a value of the Wolf and the damped shifted-force method, which have no reciprocal part:
      // the shifted (or shifted-force) Coulomb interaction without damping, 'coul/wolf 0.0' and 'coul/dsf 0.0' of
      // LAMMPS. It was refused for every method, so a deck with one of these was converted to a force field that
      // could not be read. It is taken when the force field itself names one of the two methods ('ChargeMethod',
      // read above); 'initializeEwaldParameters' refuses it for an Ewald summation chosen afterwards.
      const bool dampingOfCutOffMethod = useCharge && (chargeMethod == ChargeMethod::Wolf ||
                                                       chargeMethod == ChargeMethod::DampedShiftedForce);
      if (!isFiniteValue(alpha) || !(alpha > 0.0 || (alpha == 0.0 && dampingOfCutOffMethod)) || value.x < 0 ||
          value.y < 0 || value.z < 0)
      {
        throw std::runtime_error(
            std::format("[ForceField reader]: key '{}', value {}: alpha should be positive and finite and the "
                        "numbers of wave vectors non-negative\n",
                        "EwaldParameters", parsed_data["EwaldParameters"].dump()));
      }

      EwaldAlpha = alpha;
      numberOfWaveVectors = value;
      automaticEwald = false;
    }
    else
    {
      // (a value that is no list was passed over, and the Ewald parameters stayed those of the precision)
      throw std::runtime_error(
          std::format("[ForceField reader]: key '{}', value {} should be array of one floating point number and 3 "
                      "integer numbers\n",
                      "EwaldParameters", parsed_data["EwaldParameters"].dump()));
    }
  }

  // A cut-off is a number or "auto". Anything else was passed over without a word: "14.0" in quotes, "automatic",
  // true or a list left the cut-off at its default of 12 Angstrom (or automatic, for the charges), a default that
  // passes every check below, and the run was that of another force field than the one written.
  const auto readCutOff = [&](const char* key, auto&& set)
  {
    if (!parsed_data.contains(key)) return;
    const nlohmann::basic_json<nlohmann::raspa_map>& item = parsed_data[key];
    if (item.is_string() && caseInSensStringCompare(item.get<std::string>(), "auto"))
    {
      set(true, 0.0);
      return;
    }
    if (item.is_number())
    {
      set(false, item.get<double>());
      return;
    }
    throw std::runtime_error(
        std::format("[ForceField reader]: key '{}', value {} should be a number or \"auto\"\n", key, item.dump()));
  };
  const auto setBothVDW = [&](bool automatic, double value)
  {
    cutOffFrameworkVDWAutomatic = automatic;
    cutOffMoleculeVDWAutomatic = automatic;
    if (!automatic)
    {
      cutOffFrameworkVDW = value;
      cutOffMoleculeVDW = value;
    }
  };
  readCutOff("CutOff", setBothVDW);
  readCutOff("CutOffVDW", setBothVDW);
  readCutOff("CutOffFrameworkVDW", [&](bool automatic, double value)
             {
               cutOffFrameworkVDWAutomatic = automatic;
               if (!automatic) cutOffFrameworkVDW = value;
             });
  readCutOff("CutOffMoleculeVDW", [&](bool automatic, double value)
             {
               cutOffMoleculeVDWAutomatic = automatic;
               if (!automatic) cutOffMoleculeVDW = value;
             });
  readCutOff("CutOffCoulomb", [&](bool automatic, double value)
             {
               cutOffCoulombAutomatic = automatic;
               if (!automatic) cutOffCoulomb = value;
             });

  // a cut-off that was given is a positive length: zero, a negative number or a value outside the range of a double
  // went into the shifts and tail corrections as 1/0 and NaN
  {
    const auto requireCutOff = [](const char* key, bool automatic, double value)
    {
      if (!automatic && (!isFiniteValue(value) || !(value > 0.0)))
      {
        throw std::runtime_error(
            std::format("[ForceField reader]: '{}' should be positive and finite (or \"auto\"), not {}\n", key, value));
      }
    };
    requireCutOff("CutOffFrameworkVDW", cutOffFrameworkVDWAutomatic, cutOffFrameworkVDW);
    requireCutOff("CutOffMoleculeVDW", cutOffMoleculeVDWAutomatic, cutOffMoleculeVDW);
    requireCutOff("CutOffCoulomb", cutOffCoulombAutomatic, cutOffCoulomb);
  }

  // (a list of pairs that is no list, one pair written without the outer brackets for one, was passed over)
  for (const char* key : {"ShiftedPotentialPairs", "TruncatedPotentialPairs", "TailCorrectionPairs",
                          "NoTailCorrectionPairs"})
  {
    if (parsed_data.contains(key) && !parsed_data[key].is_array())
    {
      throw std::runtime_error(std::format(
          "[ForceField reader]: key '{}', value {} should be an array of pairs of pseudo-atom names\n", key,
          parsed_data[key].dump()));
    }
  }

  if (parsed_data.contains("ShiftedPotentialPairs"))
  {
    if (parsed_data["ShiftedPotentialPairs"].is_array())
    {
      for (auto& pair : parsed_data["ShiftedPotentialPairs"])
      {
        if (pair.size() != 2)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "ShiftedPotentialPairs", pair.dump()));
        }

        std::string stringA, stringB;
        try
        {
          stringA = pair[0].template get<std::string>();
          stringB = pair[1].template get<std::string>();
        }
        catch (nlohmann::json::exception& ex)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "ShiftedPotentialPairs", pair.dump()));
        }

        std::optional<std::size_t> indexA = findPseudoAtom(stringA);
        if (!indexA.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringA, pair.dump()));
        }

        std::optional<std::size_t> indexB = findPseudoAtom(stringB);
        if (!indexB.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringB, pair.dump()));
        }

        shiftPotentials[indexA.value() * numberOfPseudoAtoms + indexB.value()] = true;
        shiftPotentials[indexB.value() * numberOfPseudoAtoms + indexA.value()] = true;
      }
    }
  }

  if (parsed_data.contains("TruncatedPotentialPairs"))
  {
    if (parsed_data["TruncatedPotentialPairs"].is_array())
    {
      for (auto& pair : parsed_data["TruncatedPotentialPairs"])
      {
        if (pair.size() != 2)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "TruncatedPotentialPairs", pair.dump()));
        }

        std::string stringA, stringB;
        try
        {
          stringA = pair[0].template get<std::string>();
          stringB = pair[1].template get<std::string>();
        }
        catch (nlohmann::json::exception& ex)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "TruncatedPotentialPairs", pair.dump()));
        }

        std::optional<std::size_t> indexA = findPseudoAtom(stringA);
        if (!indexA.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringA, pair.dump()));
        }

        std::optional<std::size_t> indexB = findPseudoAtom(stringB);
        if (!indexB.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringB, pair.dump()));
        }

        shiftPotentials[indexA.value() * numberOfPseudoAtoms + indexB.value()] = false;
        shiftPotentials[indexB.value() * numberOfPseudoAtoms + indexA.value()] = false;
      }
    }
  }

  if (parsed_data.contains("TailCorrectionPairs"))
  {
    if (parsed_data["TailCorrectionPairs"].is_array())
    {
      for (auto& pair : parsed_data["TailCorrectionPairs"])
      {
        if (pair.size() != 2)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "TailCorrectionPairs", pair.dump()));
        }

        std::string stringA, stringB;
        try
        {
          stringA = pair[0].template get<std::string>();
          stringB = pair[1].template get<std::string>();
        }
        catch (nlohmann::json::exception& ex)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "TailCorrectionPairs", pair.dump()));
        }

        std::optional<std::size_t> indexA = findPseudoAtom(stringA);
        if (!indexA.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringA, pair.dump()));
        }

        std::optional<std::size_t> indexB = findPseudoAtom(stringB);
        if (!indexB.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringB, pair.dump()));
        }

        tailCorrections[indexA.value() * numberOfPseudoAtoms + indexB.value()] = true;
        tailCorrections[indexB.value() * numberOfPseudoAtoms + indexA.value()] = true;
      }
    }
  }

  if (parsed_data.contains("NoTailCorrectionPairs"))
  {
    if (parsed_data["NoTailCorrectionPairs"].is_array())
    {
      for (auto& pair : parsed_data["NoTailCorrectionPairs"])
      {
        if (pair.size() != 2)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "NoTailCorrectionPairs", pair.dump()));
        }

        std::string stringA, stringB;
        try
        {
          stringA = pair[0].template get<std::string>();
          stringB = pair[1].template get<std::string>();
        }
        catch (nlohmann::json::exception& ex)
        {
          throw std::runtime_error(std::format("[ForceField reader]: key '{}', value {} should be array of 2 strings\n",
                                               "NoTailCorrectionPairs", pair.dump()));
        }

        std::optional<std::size_t> indexA = findPseudoAtom(stringA);
        if (!indexA.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringA, pair.dump()));
        }

        std::optional<std::size_t> indexB = findPseudoAtom(stringB);
        if (!indexB.has_value())
        {
          throw std::runtime_error(std::format("[ForceField]: unknown pseudo atom {} in {}\n", stringB, pair.dump()));
        }

        tailCorrections[indexA.value() * numberOfPseudoAtoms + indexB.value()] = false;
        tailCorrections[indexB.value() * numberOfPseudoAtoms + indexA.value()] = false;
      }
    }
  }

  // An automatic cut-off gets its value from the simulation box. Until then it has a stand-in, that has to be above
  // the switching distance as the cut-off itself: a larger switching distance was refused before the box was known.
  if (cutOffFrameworkVDWAutomatic) cutOffFrameworkVDW = std::max(cutOffFrameworkVDW, 2.0 * switchingDistance);
  if (cutOffMoleculeVDWAutomatic) cutOffMoleculeVDW = std::max(cutOffMoleculeVDW, 2.0 * switchingDistance);

  // after knowing the tail-correction settings and the cutoff, compute the derived parameters,
  // shifts, and tail-corrections for each pair
  applySwitching(true);
  preComputeDerivedParameters();
  preComputePotentialShift();
  preComputeTailCorrection();
  updateEwaldRealSpaceTable();

  if (parsed_data.contains("ExternalFieldGridFileName"))
  {
    externalFieldGridFileName = parsed_data["ExternalFieldGridFileName"].get<std::string>();
  }

  if (parsed_data.contains("ExternalFieldPotentialEnergySurface"))
  {
    std::string potentialEnergySurfaceString = parsed_data["ExternalFieldPotentialEnergySurface"].get<std::string>();

    // an unknown name is an error (it was ignored, leaving the default surface); Eckhardt and Gonzalez-Schlegel are
    // named in the enumeration but have no energy, which was silently zero
    const std::array<std::pair<std::string_view, PotentialEnergySurfaceType>, 14> surfaces{
        {{"GridFile", PotentialEnergySurfaceType::GridFile},
         {"SecondOrderPolynomialTestFunction", PotentialEnergySurfaceType::SecondOrderPolynomialTestFunction},
         {"ThirdOrderPolynomialTestFunction", PotentialEnergySurfaceType::ThirdOrderPolynomialTestFunction},
         {"FourthOrderPolynomialTestFunction", PotentialEnergySurfaceType::FourthOrderPolynomialTestFunction},
         {"FifthOrderPolynomialTestFunction", PotentialEnergySurfaceType::FifthOrderPolynomialTestFunction},
         {"SixthOrderPolynomialTestFunction", PotentialEnergySurfaceType::SixthOrderPolynomialTestFunction},
         {"ExponentialNonPolynomialTestFunction", PotentialEnergySurfaceType::ExponentialNonPolynomialTestFunction},
         {"MullerBrown", PotentialEnergySurfaceType::MullerBrown},
         {"CylinderX", PotentialEnergySurfaceType::CylinderX},
         {"CylinderY", PotentialEnergySurfaceType::CylinderY},
         {"CylinderZ", PotentialEnergySurfaceType::CylinderZ},
         {"RectangleX", PotentialEnergySurfaceType::RectangleX},
         {"RectangleY", PotentialEnergySurfaceType::RectangleY},
         {"RectangleZ", PotentialEnergySurfaceType::RectangleZ}}};
    const auto match = std::ranges::find_if(
        surfaces, [&](const auto& entry)
        { return caseInSensStringCompare(potentialEnergySurfaceString, std::string(entry.first)); });
    if (match == surfaces.end())
    {
      throw std::runtime_error(
          std::format("[Forcefield reader]: unknown or unimplemented 'ExternalFieldPotentialEnergySurface' '{}'\n",
                      potentialEnergySurfaceString));
    }
    potentialEnergySurfaceType = match->second;
  }

  if (parsed_data.contains("ExternalFieldCylinderRadius"))
  {
    double radius = parsed_data.value("ExternalFieldCylinderRadius", parsed_data["ExternalFieldCylinderRadius"]);
    externalFieldGeometryParameters.x = radius;
  }

  if (parsed_data.contains("ExternalFieldRectangularChannelWidth"))
  {
    double width =
        parsed_data.value("ExternalFieldRectangularChannelWidth", parsed_data["ExternalFieldRectangularChannelWidth"]);
    externalFieldGeometryParameters.x = width;
  }

  if (parsed_data.contains("ExternalFieldRectangularChannelHeight"))
  {
    double height = parsed_data.value("ExternalFieldRectangularChannelHeight",
                                      parsed_data["ExternalFieldRectangularChannelHeight"]);
    externalFieldGeometryParameters.y = height;
  }

  if (parsed_data.contains("ExternalPotentialEnergySurfaceOrigin"))
  {
    potentialEnergySurfaceOrigin =
        parseDouble3("ExternalPotentialEnergySurfaceOrigin", parsed_data["ExternalPotentialEnergySurfaceOrigin"]);
  }

  // The sampling and numerical settings are read from the same file. The inner cut-off of the dual cut-off
  // scheme must lie inside every explicitly given full cut-off; automatic cut-offs are only known once the
  // system is built and are not checked here.
  double smallestExplicitCutOff = std::numeric_limits<double>::max();
  if (!cutOffFrameworkVDWAutomatic) smallestExplicitCutOff = std::min(smallestExplicitCutOff, cutOffFrameworkVDW);
  if (!cutOffMoleculeVDWAutomatic) smallestExplicitCutOff = std::min(smallestExplicitCutOff, cutOffMoleculeVDW);
  if (!cutOffCoulombAutomatic) smallestExplicitCutOff = std::min(smallestExplicitCutOff, cutOffCoulomb);
  settings.readFromJSON(parsed_data, pseudoAtoms, smallestExplicitCutOff);
  if (parsed_data.contains("TholeDamping"))
  {
    const auto& value = parsed_data["TholeDamping"];
    if (!value.is_number() || !isFiniteValue(value.get<double>()) || !(value.get<double>() > 0.0))
      throw std::runtime_error("TholeDamping must be a positive finite number");
    settings.polarization.thole = value.get<double>();
  }

  // A field read from file exists only as the interpolation grid; the energy routines have no analytic fallback
  if (potentialEnergySurfaceType == PotentialEnergySurfaceType::GridFile && !settings.useExternalFieldGrid)
  {
    throw std::runtime_error(
        "[Forcefield reader]: 'ExternalFieldPotentialEnergySurface' 'GridFile' requires 'UseExternalFieldGrid' : "
        "true\n");
  }
}

void ForceField::ensurePair14Table()
{
  if (data14.empty()) data14 = data;
}

void ForceField::setPair14SelfInteraction(std::size_t type, const VDWParameters& parameters)
{
  ensurePair14Table();
  data14[type * numberOfPseudoAtoms + type] = parameters;
}

void ForceField::markDataModified() noexcept
{
  static std::atomic<std::uint64_t> nextVersion{1};
  dataVersion = nextVersion.fetch_add(1, std::memory_order_relaxed);
}

void ForceField::applyMixingRule()
{
  mixTable(data);
  if (!data14.empty()) mixTable(data14);
  markDataModified();
}

void ForceField::mixTable(std::vector<VDWParameters>& table) const
{
  // The potentials with an epsilon (p0) and a sigma (p1) mix with the mixing rule when both pseudo-atoms use the
  // same form; the Feynman-Hibbs reduced mass (p2) of the cross pair follows from the self pairs as
  // mu_ij = 2 mu_ii mu_jj / (mu_ii + mu_jj) (mu_ii = m_i / 2). Every other combination (different forms, or a form
  // without a mixing rule such as Buckingham, Morse or Mie) keeps its entry: no interaction unless the
  // 'BinaryInteractions' (read after mixing) give one.

  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = i + 1; j < numberOfPseudoAtoms; ++j)
    {
      const VDWParameters& selfI = table[i * numberOfPseudoAtoms + i];
      const VDWParameters& selfJ = table[j * numberOfPseudoAtoms + j];

      if (selfI.type == VDWParameters::Type::None || selfJ.type == VDWParameters::Type::None)
      {
        const VDWParameters none(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None);
        table[i * numberOfPseudoAtoms + j] = none;
        table[j * numberOfPseudoAtoms + i] = none;
        continue;
      }
      if (selfI.type == VDWParameters::Type::PHAST && selfJ.type == VDWParameters::Type::PHAST)
      {
        // Smith repulsion and geometric dispersion are intrinsic to PHAST, independent of the LJ rule.
        const VDWParameters mixed = VDWParameters::mixPHAST(selfI, selfJ);
        table[i * numberOfPseudoAtoms + j] = mixed;
        table[j * numberOfPseudoAtoms + i] = mixed;
        continue;
      }
      if (selfI.type != selfJ.type || !isEpsilonSigmaForm(selfI.type)) continue;

      const double epsI = selfI.parameters.x;
      const double sigI = selfI.parameters.y;
      const double epsJ = selfJ.parameters.x;
      const double sigJ = selfJ.parameters.y;
      double mixEps = 0.0;
      double mixSigma = 0.0;
      switch (mixingRule)
      {
        case MixingRule::Lorentz_Berthelot:
          mixEps = std::sqrt(epsI * epsJ);
          mixSigma = 0.5 * (sigI + sigJ);
          break;
        case MixingRule::Jorgensen:
          mixEps = std::sqrt(epsI * epsJ);
          mixSigma = std::sqrt(sigI * sigJ);
          break;
        case MixingRule::SixthPower:
        {
          const double s6Sum = std::pow(sigI, 6.0) + std::pow(sigJ, 6.0);
          mixSigma = std::pow(0.5 * s6Sum, 1.0 / 6.0);
          mixEps =
              (s6Sum > 0.0) ? 2.0 * std::sqrt(epsI * epsJ) * (std::pow(sigI, 3.0) * std::pow(sigJ, 3.0)) / s6Sum : 0.0;
          break;
        }
      }
      double reducedMass = 0.0;
      if (selfI.type == VDWParameters::Type::FeynmannHibbs && selfI.parameters.z > 0.0 && selfJ.parameters.z > 0.0)
      {
        reducedMass = 2.0 * selfI.parameters.z * selfJ.parameters.z / (selfI.parameters.z + selfJ.parameters.z);
      }

      const VDWParameters mixed(double4(mixEps, mixSigma, reducedMass, 0.0), 0.0, 0.0, 0.0, selfI.type);
      table[i * numberOfPseudoAtoms + j] = mixed;
      table[j * numberOfPseudoAtoms + i] = mixed;
    }
  }

  // a pseudo-atom with a zero epsilon or sigma has no interaction (a zero sigma would also make the soft-core form
  // of the scaled pairs divide by zero)
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    const VDWParameters& self = table[i * numberOfPseudoAtoms + i];
    if (!isEpsilonSigmaForm(self.type) || (self.parameters.x != 0.0 && self.parameters.y != 0.0)) continue;
    // (the whole entry of no interaction, as the pairs of a pseudo-atom of type None: with the mixed parameters
    // left in place, the interpolation grids, which read the parameters and not the type, tabulated a
    // Lennard-Jones energy for a pair that has none)
    const VDWParameters none(double4(0.0, 1.0, 0.0, 0.0), 0.0, 0.0, 0.0, VDWParameters::Type::None);
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      table[i * numberOfPseudoAtoms + j] = none;
      table[j * numberOfPseudoAtoms + i] = none;
    }
  }
}

void ForceField::applySwitching(bool preserveExplicit)
{
  const bool switched =
      truncationMethod == TruncationMethod::Switched || truncationMethod == TruncationMethod::ForceSwitched;
  const VDWParameters::Type switchedType = truncationMethod == TruncationMethod::ForceSwitched
                                               ? VDWParameters::Type::LennardJonesForceSwitched
                                               : VDWParameters::Type::LennardJonesSwitched;
  auto convert = [&](std::vector<VDWParameters>& table)
  {
    for (VDWParameters& parameters : table)
    {
      const bool plainOrSwitched = parameters.type == VDWParameters::Type::LennardJones ||
                                   parameters.type == VDWParameters::Type::LennardJonesSwitched ||
                                   parameters.type == VDWParameters::Type::LennardJonesForceSwitched;
      if (plainOrSwitched && (!preserveExplicit || parameters.type == VDWParameters::Type::LennardJones))
      {
        parameters.type = switched ? switchedType : VDWParameters::Type::LennardJones;
      }
    }
  };
  convert(data);
  convert(data14);
  if (preserveExplicit)
    for (std::size_t i = 0; i < data.size(); ++i)
      if (data[i].type == VDWParameters::Type::LennardJonesSwitched ||
          data[i].type == VDWParameters::Type::LennardJonesForceSwitched)
        shiftPotentials[i] = false;
  if (switched)
  {
    // the switched forms are zero at the cutoff: nothing to shift
    for (std::size_t i = 0; i < numberOfPseudoAtoms * numberOfPseudoAtoms; ++i)
    {
      if (VDWParameters::isLennardJonesForm(data[i].type)) shiftPotentials[i] = false;
      data[i].shift = 0.0;
      if (!data14.empty()) data14[i].shift = 0.0;
    }
  }
  markDataModified();
}

void ForceField::setTruncationMethod(TruncationMethod method, double switchingDistanceVDW)
{
  truncationMethod = method;
  switchingDistance = switchingDistanceVDW;
  const bool shifted = method == TruncationMethod::Shifted;
  for (std::size_t i = 0; i < shiftPotentials.size(); ++i)
  {
    shiftPotentials[i] = shifted;
  }
  applySwitching();
  preComputeDerivedParameters();
  preComputePotentialShift();
  preComputeTailCorrection();
}

std::string ForceField::truncationMethodName(TruncationMethod method)
{
  switch (method)
  {
    case TruncationMethod::Truncated:
      return "truncated";
    case TruncationMethod::Shifted:
      return "shifted";
    case TruncationMethod::Switched:
      return "switched";
    case TruncationMethod::ForceSwitched:
      return "force-switched";
  }
  return "unknown";
}

double ForceField::cutOffVDW(std::size_t i, std::size_t j) const
{
  if (pseudoAtoms[i].framework || pseudoAtoms[j].framework)
  {
    return cutOffFrameworkVDW;
  }

  return cutOffMoleculeVDW;
}

void ForceField::preComputeDerivedParameters()
{
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      double cut_off_vdw = cutOffVDW(i, j);
      data[i * numberOfPseudoAtoms + j].computeDerivedParameters(cut_off_vdw, temperature, switchingDistance);
      if (!data14.empty())
      {
        data14[i * numberOfPseudoAtoms + j].computeDerivedParameters(cut_off_vdw, temperature, switchingDistance);
      }
    }
  }
  markDataModified();
}

void ForceField::preComputePotentialShift()
{
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      if (shiftPotentials[i * numberOfPseudoAtoms + j])
      {
        double cut_off_vdw = cutOffVDW(i, j);
        data[i * numberOfPseudoAtoms + j].computeShiftAtCutOff(cut_off_vdw);
        if (!data14.empty()) data14[i * numberOfPseudoAtoms + j].computeShiftAtCutOff(cut_off_vdw);
      }
      else
      {
        // a shift computed before the truncation method changed must not linger
        data[i * numberOfPseudoAtoms + j].shift = 0.0;
        if (!data14.empty()) data14[i * numberOfPseudoAtoms + j].shift = 0.0;
      }
    }
  }
  markDataModified();
}

void ForceField::preComputeTailCorrection()
{
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      data[i * numberOfPseudoAtoms + j].tailCorrectionEnergy = 0.0;
      data[i * numberOfPseudoAtoms + j].tailCorrectionPressure = 0.0;

      if (tailCorrections[i * numberOfPseudoAtoms + j])
      {
        // the Mie tail integral of p r^-n beyond the cutoff converges only for n > 3: the closed form divided by
        // n - 3 (inf at n = 3, a finite number of the wrong sign below)
        const VDWParameters& mie = data[i * numberOfPseudoAtoms + j];
        if (mie.type == VDWParameters::Type::Mie &&
            ((mie.parameters.x != 0.0 && !(mie.parameters.y > 3.0)) ||
             (mie.parameters.z != 0.0 && !(mie.parameters.w > 3.0))))
        {
          throw std::runtime_error(std::format(
              "[ForceField]: the Mie pair {} - {} has an exponent of 3 or less (n = {}, m = {}), for which the "
              "tail correction diverges; switch off the tail correction for this pair\n",
              pseudoAtoms[i].name, pseudoAtoms[j].name, mie.parameters.y, mie.parameters.w));
        }
        double cut_off_vdw = cutOffVDW(i, j);
        data[i * numberOfPseudoAtoms + j].tailCorrectionEnergy =
            Potentials::potentialCorrectionVDW(data[i * numberOfPseudoAtoms + j], cut_off_vdw);
        data[i * numberOfPseudoAtoms + j].tailCorrectionPressure =
            Potentials::potentialCorrectionPressure(data[i * numberOfPseudoAtoms + j], cut_off_vdw);
      }
    }
  }
  markDataModified();
}

void ForceField::preComputeCutOffDependentParameters()
{
  preComputeDerivedParameters();
  preComputePotentialShift();
  preComputeTailCorrection();
}

void ForceField::scaleSoluteInteractions(const std::vector<bool> &soluteType, double lambda)
{
  if (soluteType.size() != numberOfPseudoAtoms)
  {
    throw std::runtime_error("[ForceField]: scaleSoluteInteractions: the solute mask must have one entry per pseudo-atom\n");
  }
  if (!(lambda > 0.0))
  {
    throw std::runtime_error("[ForceField]: scaleSoluteInteractions: lambda must be positive\n");
  }

  const double sqrtLambda = std::sqrt(lambda);
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      const std::size_t soluteCount = (soluteType[i] ? 1uz : 0uz) + (soluteType[j] ? 1uz : 0uz);
      if (soluteCount == 0uz) continue;
      data[i * numberOfPseudoAtoms + j].scaleEnergy(soluteCount == 2uz ? lambda : sqrtLambda);
      if (!data14.empty()) data14[i * numberOfPseudoAtoms + j].scaleEnergy(soluteCount == 2uz ? lambda : sqrtLambda);
    }
    if (soluteType[i])
    {
      pseudoAtoms[i].charge *= sqrtLambda;
    }
  }

  preComputeDerivedParameters();
  preComputePotentialShift();
  preComputeTailCorrection();
}

std::optional<ForceField> ForceField::readForceField(std::optional<std::string> directoryName,
                                                     std::string forceFieldFileName) noexcept(false)
{
  // try to look in directory 'directoryName' if set, otherwise the local directory
  std::string filePath = directoryName.value_or(".") + "/" + forceFieldFileName;
  std::filesystem::path forceFieldPathfile = std::filesystem::path(filePath);
  if (!std::filesystem::exists(forceFieldPathfile))
  {
    // if not found, try the install directory and directory 'directoryName' in 'share/raspa3/forcefields'
    const char* env_p = std::getenv("RASPA_DIR");
    const std::filesystem::path installedPathfile =
        env_p ? std::filesystem::path(std::string(env_p) + "/share/raspa3/forcefields/" + filePath)
              : std::filesystem::path{};
    if (!env_p || !std::filesystem::exists(installedPathfile))
    {
      // a force field asked for by name that is not found is refused here, with the places looked at (it was the
      // later "No forcefield specified or found", which named neither)
      if (directoryName.has_value())
      {
        throw std::runtime_error(std::format(
            "[ForceField]: force field '{}' not found, tried '{}'{}\n", directoryName.value(), filePath,
            env_p ? std::format(" and '{}'", installedPathfile.string()) : std::string(" (RASPA_DIR is not set)")));
      }
      return std::nullopt;
    }
    forceFieldPathfile = installedPathfile;
  }

  std::ifstream forceFieldStream{forceFieldPathfile};
  if (!forceFieldStream)
  {
    return std::nullopt;
  }
  return ForceField(forceFieldPathfile.string());
}

std::string ForceField::printPseudoAtomStatus() const
{
  std::ostringstream stream;

  std::print(stream, "Pseudo-atoms\n");
  std::print(stream, "========================================================================================================================\n\n");

  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    std::print(stream, "{:3d} - {:8} framework-atom: {}\n", i, pseudoAtoms[i].name, pseudoAtoms[i].framework);
  }
  std::print(stream, "\n");
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    std::print(stream, "{:3d} - {:8} mass: {:8.5f}, charge: {:8.5f}\n", i, pseudoAtoms[i].name, pseudoAtoms[i].mass,
               pseudoAtoms[i].charge);
  }
  std::print(stream, "\n");
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    std::print(stream, "{:3d} - {:8} polarizability: {:8.5f}\n", i, pseudoAtoms[i].name, pseudoAtoms[i].polarizability);
  }
  std::print(stream, "\n");

  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    if (!pseudoAtoms[i].source.empty())
    {
      std::print(stream, "{}", wrapText(pseudoAtoms[i].source, std::format("{:3d} - ", i), "      "));
    }
  }
  std::print(stream, "\n");

  return stream.str();
}

std::vector<nlohmann::json> ForceField::jsonPseudoAtomStatus() const
{
  std::vector<nlohmann::json> jsonPseudoAtoms(numberOfPseudoAtoms);

  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    jsonPseudoAtoms[i]["name"] = pseudoAtoms[i].name;
    jsonPseudoAtoms[i]["mass"] = pseudoAtoms[i].mass;
    jsonPseudoAtoms[i]["charge"] = pseudoAtoms[i].charge;
    jsonPseudoAtoms[i]["polarizability"] = pseudoAtoms[i].polarizability;

    if (!pseudoAtoms[i].source.empty())
    {
      jsonPseudoAtoms[i]["source"] = pseudoAtoms[i].source;
    }
  }
  return jsonPseudoAtoms;
}

std::string ForceField::printCutOffAutoStatus() const
{
  std::ostringstream stream;

  if (cutOffFrameworkVDWAutomatic)
  {
    std::print(stream, "Cutoff Framework-Molecule VDW: {:9.5f} [{}]\n", cutOffFrameworkVDW,
               Units::displayedUnitOfLengthString);
  }
  if (cutOffMoleculeVDWAutomatic)
  {
    std::print(stream, "Cutoff Molecule-Molecule VDW: {:9.5f} [{}]\n", cutOffMoleculeVDW,
               Units::displayedUnitOfLengthString);
  }
  if (cutOffCoulombAutomatic)
  {
    std::print(stream, "Cutoff Coulomb: {:9.5f} [{}]\n", cutOffCoulomb, Units::displayedUnitOfLengthString);

    std::print(stream, "Ewald alpha: {}\n", EwaldAlpha);
    std::print(stream, "Ewald k-vectors: {} {} {}\n", numberOfWaveVectors.x, numberOfWaveVectors.y,
               numberOfWaveVectors.z);
  }
  if (cutOffFrameworkVDWAutomatic || cutOffMoleculeVDWAutomatic || cutOffCoulombAutomatic)
  {
    std::print(stream, "\n");
  }

  return stream.str();
}

std::string ForceField::printForceFieldStatus() const
{
  std::ostringstream stream;

  std::print(stream, "Force field status\n");
  std::print(stream, "========================================================================================================================\n\n");

  if (cutOffFrameworkVDWAutomatic)
  {
    std::print(stream, "Cutoff Framework-Molecule VDW:  auto\n");
  }
  else
  {
    std::print(stream, "Cutoff Framework-Molecule VDW: {:9.5f} [{}]\n", cutOffFrameworkVDW,
               Units::displayedUnitOfLengthString);
  }
  if (cutOffMoleculeVDWAutomatic)
  {
    std::print(stream, "Cutoff Molecule-Molecule VDW:   auto\n");
  }
  else
  {
    std::print(stream, "Cutoff Molecule-Molecule VDW:  {:9.5f} [{}]\n", cutOffMoleculeVDW,
               Units::displayedUnitOfLengthString);
  }
  if (cutOffCoulombAutomatic)
  {
    std::print(stream, "Cutoff Coulomb:                 auto\n");
  }
  else
  {
    std::print(stream, "Cutoff Coulomb:                {:9.5f} [{}]\n\n", cutOffCoulomb,
               Units::displayedUnitOfLengthString);
  }

  std::print(stream, "Overlap-criteria VDW:          {: .6e} [{}]\n\n", energyOverlapCriteria * Units::EnergyToKelvin,
             Units::displayedUnitOfEnergyString);

  if (computePolarization)
  {
    std::print(stream, "Polarization model: {}\n", mutualPolarization() ? "Mutual" : "Direct");
    if (mutualPolarization())
    {
      const auto& p = settings.polarization;
      std::print(stream, "PCG tolerance: {:.6e}, maximum iterations: {}\n", p.tolerance, p.maximumIterations);
      if (p.damping != ForceFieldSettings::Polarization::Damping::None)
        std::print(stream, "Thole damping: {} ({})\n", p.thole, dampPermanentField() ? "permanent and induced" : "induced only");
      else
        std::print(stream, "Polarization damping: none\n");
    }
  }
  std::print(stream, "{}", settings.printSamplingStatus());

  switch(mixingRule)
  {
    case ForceField::MixingRule::Lorentz_Berthelot:
      std::print(stream, "Mixing-rule: Lorentz-Berthelot\n");
      break;
    case ForceField::MixingRule::Jorgensen:
      std::print(stream, "Mixing-rule: Jorgensen\n");
      break;
    case ForceField::MixingRule::SixthPower:
      std::print(stream, "Mixing-rule: SixthPower (Waldman-Hagler)\n");
      break;
    default:
      std::unreachable();
  }
  if (std::ranges::any_of(data, [](const VDWParameters& p) { return p.type == VDWParameters::Type::PHAST; }))
    std::print(stream,
               "PHAST pairs use Smith repulsion and geometric C6, C8, C10 mixing. "
               "Stored coefficients are A [K], beta [1/A], C6, C8, C10 [K A^n].\n");
  if (phastMBD)
    std::print(stream, "PHAST-MBD: CDM replaces damped pair C6, damping {} / A, minimum images\n", phastMBDDamping);
  if (phastMBD || phastMutualPolarization) std::print(stream, "PHAST linear algebra: {}\n", phastGPU ? "CUDA" : "CPU");
  if (phastMutualPolarization)
    std::print(stream, "PHAST mutual induction: exponential Thole (2.1304 / A), Wolf field (0.13 / A)\n");
  std::print(stream, "Truncation method: {}\n", truncationMethodName(truncationMethod));
  if (truncationMethod == TruncationMethod::Switched || truncationMethod == TruncationMethod::ForceSwitched)
  {
    if (switchingDistance > 0.0)
    {
      std::print(stream, "Switching distance: {:9.5f} [{}]\n", switchingDistance, Units::displayedUnitOfLengthString);
    }
    else
    {
      std::print(stream, "Switching distance: 2 [{}] below the cutoff\n", Units::displayedUnitOfLengthString);
    }
  }

  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = i; j < numberOfPseudoAtoms; ++j)
    {
      switch (data[i * numberOfPseudoAtoms + j].type)
      {
        case VDWParameters::Type::LennardJones:
          std::print(stream, "{:8} - {:8} {:14} p₀{}: {:9.5f} [{}], p₁: {:8.5f} [{}]\n", pseudoAtoms[i].name,
                     pseudoAtoms[j].name, "Lennard-Jones", Units::displayedUnitOfEnergyConversionString,
                     Units::EnergyToKelvin * data[i * numberOfPseudoAtoms + j].parameters.x,
                     Units::displayedUnitOfEnergyString, data[i * numberOfPseudoAtoms + j].parameters.y,
                     Units::displayedUnitOfLengthString);
          std::print(stream, "{:34} shift: {:9.5f} [{}], tailcorrections: {}\n", std::string(""),
                     Units::EnergyToKelvin * data[i * numberOfPseudoAtoms + j].shift,
                     Units::displayedUnitOfEnergyString,
                     tailCorrections[i * numberOfPseudoAtoms + j] ? "true" : "false");
          break;
        case VDWParameters::Type::Morse:
          std::print(stream, "{:8} - {:8} {:14} D{}: {:9.5f} [{}], a:  {:8.5f} [{}⁻¹]\n", pseudoAtoms[i].name,
                     pseudoAtoms[j].name, "Morse", Units::displayedUnitOfEnergyConversionString,
                     Units::EnergyToKelvin * data[i * numberOfPseudoAtoms + j].parameters.x,
                     Units::displayedUnitOfEnergyString, data[i * numberOfPseudoAtoms + j].parameters.y,
                     Units::displayedUnitOfLengthString);
          std::print(stream, "{:34} r0     {:9.5f} [{}]\n", std::string(""),
                     data[i * numberOfPseudoAtoms + j].parameters.z, Units::displayedUnitOfLengthString);
          break;
        case VDWParameters::Type::None:
          std::print(stream, "{:8} - {:8} None\n", pseudoAtoms[i].name, pseudoAtoms[j].name);
          break;
        default:
        {
          const VDWParameters& vdw = data[i * numberOfPseudoAtoms + j];
          VDWParameters::ParameterMetadata metadata = VDWParameters::parameterMetadata(vdw.type);
          std::string parameterString{};
          for (std::size_t k = 0; k < metadata.count; ++k)
          {
            double value = k < 4 ? vdw.parameters[k] : vdw.parameters2[k - 4];
            if (metadata.isEnergy[k])
            {
              value *= Units::EnergyToKelvin;
            }
            std::format_to(std::back_inserter(parameterString), "p{}: {:9.5f}{}", k, value,
                           k + 1 < metadata.count ? ", " : "");
          }
          std::print(stream, "{:8} - {:8} {} {}\n", pseudoAtoms[i].name, pseudoAtoms[j].name,
                     VDWParameters::nameOfType(vdw.type), parameterString);
          std::print(stream, "{:34} shift: {:9.5f} [{}], tailcorrections: {}\n", std::string(""),
                     Units::EnergyToKelvin * vdw.shift, Units::displayedUnitOfEnergyString,
                     tailCorrections[i * numberOfPseudoAtoms + j] ? "true" : "false");
          break;
        }
      }
    }
  }
  std::print(stream, "\n");

  if (!data14.empty())
  {
    std::print(stream, "Pair parameters of the intramolecular 1-4 pairs (where they differ from the pair table)\n");
    for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
    {
      for (std::size_t j = i; j < numberOfPseudoAtoms; ++j)
      {
        const VDWParameters& vdw = data14[i * numberOfPseudoAtoms + j];
        if (vdw == data[i * numberOfPseudoAtoms + j]) continue;
        if (vdw.type == VDWParameters::Type::None)
        {
          std::print(stream, "{:8} - {:8} None\n", pseudoAtoms[i].name, pseudoAtoms[j].name);
          continue;
        }
        VDWParameters::ParameterMetadata metadata = VDWParameters::parameterMetadata(vdw.type);
        std::string parameterString{};
        for (std::size_t k = 0; k < metadata.count; ++k)
        {
          double value = k < 4 ? vdw.parameters[k] : vdw.parameters2[k - 4];
          if (metadata.isEnergy[k]) value *= Units::EnergyToKelvin;
          std::format_to(std::back_inserter(parameterString), "p{}: {:9.5f}{}", k, value,
                         k + 1 < metadata.count ? ", " : "");
        }
        std::print(stream, "{:8} - {:8} {} {}\n", pseudoAtoms[i].name, pseudoAtoms[j].name,
                   VDWParameters::nameOfType(vdw.type), parameterString);
      }
    }
    std::print(stream, "\n");
  }

  std::print(stream, "{}", settings.printInterpolationGridStatus());

  if (automaticEwald)
  {
    std::print(stream, "Ewald precision: {}\n", EwaldPrecision);
    std::print(stream, "Ewald alpha: {}\n", EwaldAlpha);
    std::print(stream, "Ewald k-vectors: {} {} {}\n", numberOfWaveVectors.x, numberOfWaveVectors.y,
               numberOfWaveVectors.z);
  }
  else
  {
    std::print(stream, "Ewald alpha: {}\n", EwaldAlpha);
    std::print(stream, "Ewald k-vectors: {} {} {}\n", numberOfWaveVectors.x, numberOfWaveVectors.y,
               numberOfWaveVectors.z);
  }
  std::print(stream, "\n\n");

  return stream.str();
}

nlohmann::json ForceField::jsonForceFieldStatus() const
{
  nlohmann::json status;
  std::size_t n_interactions = static_cast<std::size_t>(static_cast<double>(numberOfPseudoAtoms) *
                                                        (static_cast<double>(numberOfPseudoAtoms) + 1.0) / 2.0);
  std::vector<nlohmann::json> interactions(n_interactions);

  std::size_t count = 0;
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = i; j < numberOfPseudoAtoms; ++j)
    {
      switch (data[i * numberOfPseudoAtoms + j].type)
      {
        case VDWParameters::Type::LennardJones:
          interactions[count]["typeA"] = pseudoAtoms[i].name;
          interactions[count]["typeB"] = pseudoAtoms[j].name;
          interactions[count]["potential"] = "Lennard-Jones";
          interactions[count]["ε/kʙ [K]"] = data[i * numberOfPseudoAtoms + j].parameters.x * Units::EnergyToKelvin;
          interactions[count]["σ [Å]"] = data[i * numberOfPseudoAtoms + j].parameters.y;
          interactions[count]["shift [K]"] = data[i * numberOfPseudoAtoms + j].shift * Units::EnergyToKelvin;
          interactions[count]["tailCorrections"] = tailCorrections[i * numberOfPseudoAtoms + j];
          break;
        case VDWParameters::Type::PHAST:
        {
          const auto& p = data[i * numberOfPseudoAtoms + j];
          interactions[count] = {{"typeA", pseudoAtoms[i].name},
                                 {"typeB", pseudoAtoms[j].name},
                                 {"potential", "PHAST"},
                                 {"beta [1/A]", p.parameters.y},
                                 {"rho [A]", p.parameters2.y},
                                 {"A [K]", p.parameters.x * Units::EnergyToKelvin},
                                 {"C6 [K A^6]", p.parameters.z * Units::EnergyToKelvin},
                                 {"C8 [K A^8]", p.parameters.w * Units::EnergyToKelvin},
                                 {"C10 [K A^10]", p.parameters2.x * Units::EnergyToKelvin},
                                 {"shift [K]", p.shift * Units::EnergyToKelvin},
                                 {"tailCorrections", bool(tailCorrections[i * numberOfPseudoAtoms + j])}};
          break;
        }
        case VDWParameters::Type::Morse:
          interactions[count]["typeA"] = pseudoAtoms[i].name;
          interactions[count]["typeB"] = pseudoAtoms[j].name;
          interactions[count]["potential"] = "Morse";
          interactions[count]["D/kʙ [K]"] =
              data[i * numberOfPseudoAtoms + j].parameters.x *
              Units::EnergyToKelvin;
          interactions[count]["a [Å⁻¹]"] =
              data[i * numberOfPseudoAtoms + j].parameters.y;
          interactions[count]["r0 [Å]"] =
              data[i * numberOfPseudoAtoms + j].parameters.z;
          interactions[count]["tailCorrections"] =
              tailCorrections[i * numberOfPseudoAtoms + j];
          break;
        case VDWParameters::Type::None:
          interactions[count]["typeA"] = pseudoAtoms[i].name;
          interactions[count]["typeB"] = pseudoAtoms[j].name;
          interactions[count]["potential"] = "None";
          break;
        default:
        {
          // every other potential, as in the text report: its name and its parameters in the order of the input
          // (the energies in K). Left out, the entry of such a pair was a JSON null, also that of a Lennard-Jones
          // pair once the truncation made it a switched or force-switched one.
          const VDWParameters& vdw = data[i * numberOfPseudoAtoms + j];
          const VDWParameters::ParameterMetadata metadata = VDWParameters::parameterMetadata(vdw.type);
          std::vector<double> parameters(metadata.count);
          for (std::size_t k = 0; k < metadata.count; ++k)
          {
            parameters[k] = k < 4 ? vdw.parameters[k] : vdw.parameters2[k - 4];
            if (metadata.isEnergy[k]) parameters[k] *= Units::EnergyToKelvin;
          }
          interactions[count]["typeA"] = pseudoAtoms[i].name;
          interactions[count]["typeB"] = pseudoAtoms[j].name;
          interactions[count]["potential"] = VDWParameters::nameOfType(vdw.type);
          interactions[count]["parameters"] = parameters;
          interactions[count]["shift [K]"] = vdw.shift * Units::EnergyToKelvin;
          interactions[count]["tailCorrections"] = tailCorrections[i * numberOfPseudoAtoms + j];
          break;
        }
      }
      count++;
    }
  }
  status["interactions"] = interactions;
  if (computePolarization) status["polarizationModel"] = mutualPolarization() ? "Mutual" : "Direct";
  if (mutualPolarization())
  {
    const auto& p = settings.polarization;
    const bool thole = p.damping != ForceFieldSettings::Polarization::Damping::None;
    status["polarizationSolver"] = "PCG";
    status["polarizationTolerance"] = p.tolerance;
    status["polarizationMaximumIterations"] = p.maximumIterations;
    status["polarizationDamping"] = dampPermanentField() ? "TholeFull" : thole ? "Thole" : "None";
    if (thole) status["tholeDamping"] = p.thole;
  }
  if (phastMutualPolarization) status["PHASTMutualPolarization"] = true;
  if (phastMBD || phastMutualPolarization) status["PHASTGPU"] = phastGPU;
  if (phastMBD)
  {
    status["PHASTMBD"] = true;
    status["PHASTMBDDamping"] = phastMBDDamping;
  }
  if (automaticEwald)
  {
    status["Ewald"]["precision"] = EwaldPrecision;
    if (dipoleEwald()) status["Ewald"]["dipolePrecision"] = true;
  }
  status["Ewald"]["alpha"] = EwaldAlpha;
  status["Ewald"]["kVectors"] = {numberOfWaveVectors.x, numberOfWaveVectors.y, numberOfWaveVectors.z};

  return status;
}

std::optional<std::size_t> ForceField::findPseudoAtom(const std::string& name) const
{
  std::vector<PseudoAtom>::const_iterator match =
      std::find_if(pseudoAtoms.begin(), pseudoAtoms.end(), [&name](const PseudoAtom& x) { return x.name == name; });
  if (match != std::end(pseudoAtoms))
  {
    return static_cast<std::size_t>(std::distance(pseudoAtoms.begin(), match));
  }

  return std::nullopt;
}

std::optional<std::size_t> ForceField::findPseudoAtom(const std::vector<PseudoAtom> pseudoAtoms,
                                                      const std::string& name)
{
  std::vector<PseudoAtom>::const_iterator match =
      std::find_if(pseudoAtoms.begin(), pseudoAtoms.end(), [&name](const PseudoAtom& x) { return x.name == name; });
  if (match != std::end(pseudoAtoms))
  {
    return static_cast<std::size_t>(std::distance(pseudoAtoms.begin(), match));
  }

  return std::nullopt;
}

void ForceField::setAutomaticEwaldWaveVectors(const SimulationBox& simulationBox, double tol1)
{
  // The reciprocal sum runs over the wave vectors inside the sphere |k| <= k_max = 2 alpha tol1, which is what the
  // precision is derived for. A wave vector k = 2 pi (h_1 b_1 + h_2 b_2 + h_3 b_3) has h_i = k . a_i / (2 pi), so
  // inside the sphere |h_i| <= |a_i| k_max / (2 pi) = |a_i| alpha tol1 / pi: the range of the indices follows from
  // the lengths of the lattice vectors, and the sphere itself is cut in k (reciprocalCutOffSquared).
  //
  // The ranges were taken from the perpendicular widths (the reach along b_i alone, smaller than |a_i| in a skewed
  // cell) with a sphere in the integer indices: in a monoclinic, triclinic or hexagonal cell wave vectors inside
  // the sphere were left out and the sum fell short of its precision, and in an orthorhombic cell that is not
  // cubic the integer sphere reached well past k_max along the short edges.
  const double3 lengths = simulationBox.lengths();
  const double reach = EwaldAlpha * tol1 / std::numbers::pi;
  numberOfWaveVectors = int3(std::max(1, static_cast<std::int32_t>(std::floor(lengths.x * reach))),
                             std::max(1, static_cast<std::int32_t>(std::floor(lengths.y * reach))),
                             std::max(1, static_cast<std::int32_t>(std::floor(lengths.z * reach))));

  const double maximumWaveVector = 2.0 * EwaldAlpha * tol1;
  reciprocalCutOffSquared = maximumWaveVector * maximumWaveVector;

  // no cut in the integer indices: every index triplet in range is tested against the sphere in k
  reciprocalIntegerCutOffSquared = static_cast<std::size_t>(numberOfWaveVectors.x * numberOfWaveVectors.x +
                                                            numberOfWaveVectors.y * numberOfWaveVectors.y +
                                                            numberOfWaveVectors.z * numberOfWaveVectors.z);
}

// The product of the Ewald alpha and the cut-off, and the reach of the wave vectors in units of 2 alpha, that follow
// from a relative precision 'eps'. None where the precision is too loose for the cut-off.
static std::optional<std::pair<double, double>> automaticEwaldEstimate(double eps, double cutOff)
{
  // The estimate holds for a precision well below 1 / r_c. At eps r_c = 1 the first logarithm is zero, alpha
  // infinite and the wave-vector count the conversion of a NaN to an integer; a little below it the argument of
  // the last logarithm passes one and its root is that of a negative number.
  // Each argument is checked before its logarithm is taken: a zero precision or cut-off made the first one
  // -inf and the product with it 0 * inf = NaN, which fast-math comparisons do not reliably catch.
  const double tolArgument = eps * cutOff;
  if (!(cutOff > 0.0) || !(tolArgument > 0.0) || !(tolArgument < 1.0)) return std::nullopt;
  const double tol = std::sqrt(std::abs(std::log(tolArgument)));
  const double alphaArgument = tolArgument * tol;
  if (!(alphaArgument > 0.0) || !(alphaArgument < 1.0)) return std::nullopt;
  const double alphaTimesCutOff = std::sqrt(std::abs(std::log(alphaArgument)));
  const double scale = 2.0 * tol * alphaTimesCutOff / cutOff;
  const double tol1Argument = tolArgument * scale * scale;
  if (!(tol1Argument > 0.0) || !(tol1Argument < 1.0)) return std::nullopt;
  return std::pair{alphaTimesCutOff, std::sqrt(-std::log(tol1Argument))};
}

bool ForceField::automaticCutOffIsUsable(double cutOff) const
{
  if (cutOffCoulombAutomatic && automaticEwald && useCharge && chargeMethod == ChargeMethod::Ewald &&
      !automaticEwaldEstimate(std::min(std::fabs(EwaldPrecision), 0.5), cutOff))
  {
    return false;
  }
  if (switchingDistance < cutOff) return true;
  const auto isSwitched = [](const VDWParameters& pair)
  {
    return pair.type == VDWParameters::Type::LennardJonesSwitched ||
           pair.type == VDWParameters::Type::LennardJonesForceSwitched;
  };
  for (std::size_t i = 0; i < numberOfPseudoAtoms; ++i)
  {
    for (std::size_t j = 0; j < numberOfPseudoAtoms; ++j)
    {
      const std::size_t pair = i * numberOfPseudoAtoms + j;
      const bool automatic = pseudoAtoms[i].framework || pseudoAtoms[j].framework ? cutOffFrameworkVDWAutomatic
                                                                                  : cutOffMoleculeVDWAutomatic;
      if (automatic && (isSwitched(data[pair]) || (!data14.empty() && isSwitched(data14[pair])))) return false;
    }
  }
  return true;
}

void ForceField::initializeEwaldParameters(const SimulationBox& simulationBox)
{
  // (an alpha of zero is read for the Wolf and damped shifted-force methods only; a system that then chooses the
  // Ewald summation with it would have an infinite reciprocal-space prefactor)
  if (!automaticEwald && useCharge && chargeMethod == ChargeMethod::Ewald && !(EwaldAlpha > 0.0))
  {
    throw std::runtime_error(std::format(
        "[ForceField]: an Ewald alpha of {} cannot be used for the Ewald summation; give a positive alpha in "
        "'EwaldParameters' or use 'EwaldPrecision'\n",
        EwaldAlpha));
  }
  if (automaticEwald)
  {
    // compute the alpha-parameter and max k-vectors from the relative precision
    double eps = std::min(std::fabs(EwaldPrecision), 0.5);

    const std::optional<std::pair<double, double>> estimate = automaticEwaldEstimate(eps, cutOffCoulomb);
    if (!estimate)
    {
      // (a force field that does not use the Ewald summation keeps the parameters it has)
      if (useCharge && chargeMethod == ChargeMethod::Ewald)
      {
        throw std::runtime_error(std::format(
            "[ForceField]: an 'EwaldPrecision' of {} is too loose for a Coulomb cut-off of {} Angstrom to derive "
            "the Ewald parameters from; use a smaller precision (the default is 1e-6) or give 'EwaldParameters'\n",
            EwaldPrecision, cutOffCoulomb));
      }
    }
    else
    {
      auto [alphaTimesCutOff, tol1] = *estimate;
      if (dipoleEwald())
      {
        // Dipole forces use third derivatives of erfc(alpha*r)/r. Bound
        // the radial third derivative at rc relative to 6/rc^4. In k-space
        // integrate the k^3 exp(-k^2/(4 alpha^2)) force envelope outside
        // the reciprocal sphere. Never relax the charge estimates.
        const auto reach = [eps](double lower, auto tail)
        {
          if (tail(lower) <= eps) return lower;
          double upper = std::max(2.0, lower);
          while (tail(upper) > eps) upper *= 2.0;
          for (int i = 0; i < 48; ++i)
          {
            const double mid = 0.5 * (lower + upper);
            if (tail(mid) > eps) lower = mid;
            else upper = mid;
          }
          return upper;
        };
        alphaTimesCutOff = reach(alphaTimesCutOff, [](double x)
        {
          const double t = x * x;
          return std::erfc(x) + 2.0 * std::numbers::inv_sqrtpi * x * std::exp(-t) *
                                    (1.0 + (2.0 / 3.0) * t * (1.0 + t));
        });
        tol1 = reach(tol1, [](double y) { return (1.0 + y * y) * std::exp(-y * y); });
      }
      EwaldAlpha = alphaTimesCutOff / cutOffCoulomb;

      setAutomaticEwaldWaveVectors(simulationBox, tol1);
    }
  }

  updateEwaldRealSpaceTable();
}

void ForceField::updateEwaldRealSpaceTable()
{
  if (!useEwaldRealSpaceTable || !(EwaldAlpha > 0.0) || !(cutOffCoulomb > 0.0) || !isFiniteValue(cutOffCoulomb))
  {
    ewaldRealSpaceTable = EwaldRealSpaceTable{};
    return;
  }
  if (ewaldRealSpaceTable.matches(EwaldAlpha, cutOffCoulomb)) return;
  ewaldRealSpaceTable.build(EwaldAlpha, cutOffCoulomb);
}

void ForceField::initializeAutomaticCutOff(const SimulationBox& simulationBox)
{
  double3 perpendicularWidths = simulationBox.perpendicularWidths();

  double smallest_perpendicular_width = std::min({perpendicularWidths.x, perpendicularWidths.y, perpendicularWidths.z});

  // Just under half the smallest width, so that a pair at exactly half a width (two sites half a lattice vector
  // apart) is outside it for both of its images. The next double below: subtracting the machine epsilon, the
  // spacing of the doubles at one, changed nothing for a width above four Angstrom, where the spacing is larger,
  // and such a pair was in or out by the rounding of its separation.
  const double automaticCutOff = std::nextafter(0.5 * smallest_perpendicular_width, 0.0);

  const double oldCutOffFrameworkVDW = cutOffFrameworkVDW;
  const double oldCutOffMoleculeVDW = cutOffMoleculeVDW;

  if (cutOffFrameworkVDWAutomatic)
  {
    cutOffFrameworkVDW = automaticCutOff;
  }

  if (cutOffMoleculeVDWAutomatic)
  {
    cutOffMoleculeVDW = automaticCutOff;
  }

  // the shifts, tail corrections and switching constants were evaluated at the previous cut-offs
  if (cutOffFrameworkVDW != oldCutOffFrameworkVDW || cutOffMoleculeVDW != oldCutOffMoleculeVDW)
  {
    preComputeCutOffDependentParameters();
  }

  if (cutOffCoulombAutomatic)
  {
    cutOffCoulomb = automaticCutOff;
  }

  // explicitly given 'EwaldParameters' are kept, also with an automatic Coulomb cutoff
  if (cutOffCoulombAutomatic && automaticEwald)
    initializeEwaldParameters(simulationBox);
  else
    updateEwaldRealSpaceTable();
}

ForceField::ChargeMethod ForceField::chargeMethodFromString(const std::string& value)
{
  if (caseInSensStringCompare(value, "Ewald")) return ChargeMethod::Ewald;
  if (caseInSensStringCompare(value, "Coulomb")) return ChargeMethod::Coulomb;
  if (caseInSensStringCompare(value, "Wolf")) return ChargeMethod::Wolf;
  if (caseInSensStringCompare(value, "DampedShiftedForce") ||
      caseInSensStringCompare(value, "Damped-Shifted-Force") || caseInSensStringCompare(value, "DSF"))
  {
    return ChargeMethod::DampedShiftedForce;
  }
  if (caseInSensStringCompare(value, "ModifiedShiftedForce") ||
      caseInSensStringCompare(value, "Modified-Shifted-Force") || caseInSensStringCompare(value, "MSF") ||
      caseInSensStringCompare(value, "mDSF"))
  {
    return ChargeMethod::ModifiedShiftedForce;
  }
  if (caseInSensStringCompare(value, "ZeroDipole") || caseInSensStringCompare(value, "Zero-Dipole") ||
      caseInSensStringCompare(value, "ZD"))
  {
    return ChargeMethod::ZeroDipole;
  }
  throw std::runtime_error(std::format("Unknown charge method '{}'", value));
}

std::string_view ForceField::chargeMethodName(ChargeMethod method)
{
  switch (method)
  {
    case ChargeMethod::Ewald:
      return "Ewald";
    case ChargeMethod::Coulomb:
      return "Coulomb";
    case ChargeMethod::Wolf:
      return "Wolf";
    case ChargeMethod::DampedShiftedForce:
      return "DampedShiftedForce";
    case ChargeMethod::ModifiedShiftedForce:
      return "ModifiedShiftedForce";
    case ChargeMethod::ZeroDipole:
      return "ZeroDipole";
  }
  std::unreachable();
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ForceField& f)
{
  // Without orientation rows, the guest-field flag or PHAST the file is the plain upstream version 1, which every
  // reader understands. Anything else is written under the fork tag: a plain number here would collide with the
  // upstream numbering (upstream version 2 has the guest-field flag but no rows). Layout 2 adds the PHAST settings,
  // so that an older reader refuses an unknown pair type instead of reading it as no interaction.
  const bool phastLayout =
      f.phastMutualPolarization || f.phastMBD || f.phastGPU ||
      std::ranges::any_of(f.data, [](const VDWParameters& p) { return p.type == VDWParameters::Type::PHAST; }) ||
      std::ranges::any_of(f.data14, [](const VDWParameters& p) { return p.type == VDWParameters::Type::PHAST; });
  const bool forkLayout = phastLayout || !f.orientationRows.empty() || f.useEwaldGuestPolarization;
  archive << (forkLayout ? (ForceField::forkArchiveTag | (phastLayout ? 2u : 1u)) : std::uint64_t{1});

  archive << f.data;
  archive << f.data14;
  archive << f.truncationMethod;
  archive << f.switchingDistance;
  archive << f.cmapMaps;
  archive << f.shiftPotentials;
  archive << f.tailCorrections;
  archive << f.cutOffFrameworkVDWAutomatic;
  archive << f.cutOffFrameworkVDW;
  archive << f.cutOffMoleculeVDWAutomatic;
  archive << f.cutOffMoleculeVDW;
  archive << f.cutOffCoulombAutomatic;
  archive << f.cutOffCoulomb;
  archive << f.temperature;

  archive << f.numberOfPseudoAtoms;
  archive << f.pseudoAtoms;

  archive << f.chargeMethod;

  archive << f.EwaldPrecision;
  archive << f.EwaldAlpha;
  archive << f.modifiedShiftedForceBeta;
  archive << f.numberOfWaveVectors;
  archive << f.reciprocalIntegerCutOffSquared;
  archive << f.reciprocalCutOffSquared;
  archive << f.automaticEwald;
  archive << f.useCharge;
  archive << f.omitEwaldFourier;

  archive << f.energyOverlapCriteria;

  archive << f.omitInterInteractions;

  archive << f.computePolarization;
  archive << f.omitInterPolarization;
  if (forkLayout) archive << f.useEwaldGuestPolarization;

  archive << f.potentialEnergySurfaceType;
  archive << f.potentialEnergySurfaceOrigin;
  archive << f.externalFieldGridFileName;
  archive << f.externalFieldGeometryParameters;

  archive << f.settings;
  // the mixing rule, used again whenever the pair tables are re-mixed after a restart
  archive << f.mixingRule;
  if (forkLayout)
  {
    archive << f.orientationRows.size();
    for (const auto& row : f.orientationRows)
    {
      archive << row.host << row.center << row.terminal << row.angular;
      for (std::size_t i = 0; i < 13u; ++i) archive << row.p[i];
      archive << row.switchOn;
    }
  }
  if (phastLayout) archive << f.phastMutualPolarization << f.phastMBD << f.phastMBDDamping << f.phastGPU;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ForceField& f)
{
  return ForceField::readArchive(archive, f, false);
}

Archive<std::ifstream>& ForceField::readArchive(Archive<std::ifstream>& archive, ForceField& f, bool writtenByFork)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;

  // The layouts this reader knows:
  //   plain 1            upstream and fork: no guest-field flag, no orientation rows
  //   plain 2 (upstream) guest-field flag after omitInterPolarization, no orientation rows
  //   plain 2 (fork)     no guest-field flag, orientation rows with 10 parameters
  //   plain 3, 4         (fork) rows with 13 parameters; 4 adds the switch radius
  //   plain 5            (fork) guest-field flag, rows with 13 parameters and the switch radius
  //   tag | 1            (fork) as plain 5
  //   plain 6, tag | 2   (fork) as plain 5, then the PHAST settings
  bool guestFlag{false};
  bool rows{false};
  std::size_t rowParameters{13};
  bool switchRadius{false};
  bool phastFields{false};
  bool ambiguousPlainTwo{false};
  if ((versionNumber & ForceField::forkArchiveTagMask) == ForceField::forkArchiveTag)
  {
    const std::uint64_t layout = versionNumber & ~ForceField::forkArchiveTagMask;
    if (layout < 1 || layout > ForceField::forkArchiveLayout)
      throw std::runtime_error(std::format("Invalid fork layout {} reading 'ForceField' (this build reads 1..{})\n",
                                           layout, ForceField::forkArchiveLayout));
    guestFlag = rows = switchRadius = true;
    phastFields = layout >= 2;
  }
  else if (versionNumber == 0 || versionNumber > f.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'ForceField' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }
  else if (versionNumber == 2)
  {
    ambiguousPlainTwo = true;
  }
  else if (versionNumber >= 3)
  {
    rows = true;
    switchRadius = versionNumber >= 4;
    guestFlag = versionNumber >= 5;
    phastFields = versionNumber >= 6;
  }

  archive >> f.data;
  archive >> f.data14;
  archive >> f.truncationMethod;
  archive >> f.switchingDistance;
  archive >> f.cmapMaps;
  archive >> f.shiftPotentials;
  archive >> f.tailCorrections;
  archive >> f.cutOffFrameworkVDWAutomatic;
  archive >> f.cutOffFrameworkVDW;
  archive >> f.cutOffMoleculeVDWAutomatic;
  archive >> f.cutOffMoleculeVDW;
  archive >> f.cutOffCoulombAutomatic;
  archive >> f.cutOffCoulomb;
  archive >> f.temperature;

  archive >> f.numberOfPseudoAtoms;
  archive >> f.pseudoAtoms;

  archive >> f.chargeMethod;

  archive >> f.EwaldPrecision;
  archive >> f.EwaldAlpha;
  archive >> f.modifiedShiftedForceBeta;
  archive >> f.numberOfWaveVectors;
  archive >> f.reciprocalIntegerCutOffSquared;
  archive >> f.reciprocalCutOffSquared;
  archive >> f.automaticEwald;
  archive >> f.useCharge;
  archive >> f.omitEwaldFourier;

  archive >> f.energyOverlapCriteria;

  archive >> f.omitInterInteractions;

  archive >> f.computePolarization;
  archive >> f.omitInterPolarization;
  f.useEwaldGuestPolarization = false;
  if (ambiguousPlainTwo)
  {
    // Read the next eight bytes as one word. In the fork layout they are the external-field type (0..16); in the
    // upstream layout they are the guest-field flag (0 or 1) followed by the low seven bytes of that type.
    std::uint64_t word{};
    archive >> word;
    constexpr std::uint64_t lastType = std::to_underlying(PotentialEnergySurfaceType::RectangleZ);
    bool upstream{};
    if (word >= 256)
      upstream = true;  // a type above 255 does not exist: the low byte is the flag
    else if (word >= 2)
      upstream = false;  // neither 0 nor 1 can be the flag
    else
      upstream = !writtenByFork;  // type None/GridFile vs. flag with type None: the byte stream cannot tell
    if (upstream)
    {
      if ((word & 0xFFu) > 1u) throw std::runtime_error("Invalid guest-field flag reading 'ForceField'\n");
      std::uint8_t highByte{};
      archive >> highByte;
      const std::uint64_t type = (word >> 8) | (static_cast<std::uint64_t>(highByte) << 56);
      if (type > lastType) throw std::runtime_error("Invalid external-field type reading 'ForceField'\n");
      f.useEwaldGuestPolarization = (word & 0xFFu) != 0;
      f.potentialEnergySurfaceType = static_cast<PotentialEnergySurfaceType>(type);
    }
    else
    {
      if (word > lastType) throw std::runtime_error("Invalid external-field type reading 'ForceField'\n");
      f.potentialEnergySurfaceType = static_cast<PotentialEnergySurfaceType>(word);
      rows = true;
      rowParameters = 10;
    }
  }
  else
  {
    if (guestFlag) archive >> f.useEwaldGuestPolarization;
    archive >> f.potentialEnergySurfaceType;
  }
  archive >> f.potentialEnergySurfaceOrigin;
  archive >> f.externalFieldGridFileName;
  archive >> f.externalFieldGeometryParameters;

  archive >> f.settings;
  archive >> f.mixingRule;
  f.orientationRows.clear();
  if (rows)
  {
    std::size_t n{};
    archive >> n;
    if (n > 100000) throw std::runtime_error("Bad orientation row count in restart");
    f.orientationRows.resize(n);
    for (auto& row : f.orientationRows)
    {
      archive >> row.host >> row.center >> row.terminal >> row.angular;
      if (std::max({row.host, row.center, row.terminal}) >= f.pseudoAtoms.size())
        throw std::runtime_error("Invalid orientation type in restart");
      for (std::size_t i = 0; i < rowParameters; ++i) archive >> row.p[i];
      if (switchRadius) archive >> row.switchOn;
      const auto& p = row.p;
      if (row.switchOn != 0.0 && !(row.angular && row.switchOn > 0.0 && row.switchOn < p[9] && isFiniteValue(p[9])))
        throw std::runtime_error("Invalid angular Morse switch radius in restart");
      if (p[10] != 0.0 &&
          !(row.angular && std::abs(p[11]) <= 1.0 && p[12] > 0 && p[12] <= std::numeric_limits<double>::max() &&
            1.0 / p[12] <= std::numeric_limits<double>::max() && p[2] + p[10] > 0 && p[2] + p[10] < p[9] &&
            p[2] < p[9]))
        throw std::runtime_error("Invalid angular Morse shift in restart");
    }
  }
  f.phastMutualPolarization = f.phastMBD = f.phastGPU = false;
  f.phastMBDDamping = 3.042;
  if (phastFields) archive >> f.phastMutualPolarization >> f.phastMBD >> f.phastMBDDamping >> f.phastGPU;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("ForceField: Error in binary restart\n"));
  }
#endif

  // derived from EwaldAlpha and cutOffCoulomb, not stored
  f.markDataModified();
  f.updateEwaldRealSpaceTable();

  return archive;
}

void ForceField::validatePolarization() const
{
  using P = ForceFieldSettings::Polarization;
  const auto& p = settings.polarization;
  if (p.model == P::Model::Direct) return;
  if (!mutualPolarization() || !computePolarization || !usesEwaldFourier() || !useEwaldGuestPolarization ||
      omitInterPolarization || omitInterInteractions)
    throw std::runtime_error("Mutual polarization requires ComputePolarization, full Ewald and the full guest field");
  if (p.damping != P::Damping::None &&
      ((p.damping != P::Damping::Thole && !dampPermanentField()) || !isFiniteValue(p.thole) || !(p.thole > 0.0)))
    throw std::runtime_error("Mutual polarization with Thole damping requires positive TholeDamping in the force field");
  if (!isFiniteValue(p.tolerance) || !(p.tolerance > 0.0 && p.tolerance < 1.0) || !p.maximumIterations)
    throw std::runtime_error("PolarizationTolerance must be in (0,1) and PolarizationMaximumIterations must be positive");
  for (const auto& a : pseudoAtoms)
    if (!isFiniteValue(a.polarizability) || a.polarizability < 0.0)
      throw std::runtime_error("Mutual polarization requires finite, nonnegative polarizabilities");
}

bool ForceField::operator==(const ForceField& other) const
{
  // first the cheap ones
  if (cutOffFrameworkVDW != other.cutOffFrameworkVDW || cutOffMoleculeVDW != other.cutOffMoleculeVDW ||
      cutOffCoulomb != other.cutOffCoulomb || numberOfPseudoAtoms != other.numberOfPseudoAtoms ||
      energyOverlapCriteria != other.energyOverlapCriteria || EwaldPrecision != other.EwaldPrecision ||
      EwaldAlpha != other.EwaldAlpha || modifiedShiftedForceBeta != other.modifiedShiftedForceBeta ||
      numberOfWaveVectors != other.numberOfWaveVectors || automaticEwald != other.automaticEwald ||
      useCharge != other.useCharge || omitEwaldFourier != other.omitEwaldFourier ||
      chargeMethod != other.chargeMethod || !(settings == other.settings) || data14.size() != other.data14.size() ||
      truncationMethod != other.truncationMethod || switchingDistance != other.switchingDistance ||
      orientationRows != other.orientationRows || cmapMaps != other.cmapMaps || mixingRule != other.mixingRule ||
      reciprocalIntegerCutOffSquared != other.reciprocalIntegerCutOffSquared ||
      reciprocalCutOffSquared != other.reciprocalCutOffSquared ||
      // what else changes the energy: the polarization terms, the omitted interactions and the external field
      computePolarization != other.computePolarization || omitInterPolarization != other.omitInterPolarization ||
      useEwaldGuestPolarization != other.useEwaldGuestPolarization ||
      phastMutualPolarization != other.phastMutualPolarization || phastMBD != other.phastMBD ||
      phastMBDDamping != other.phastMBDDamping || omitInterInteractions != other.omitInterInteractions ||
      potentialEnergySurfaceType != other.potentialEnergySurfaceType ||
      potentialEnergySurfaceOrigin != other.potentialEnergySurfaceOrigin ||
      externalFieldGridFileName != other.externalFieldGridFileName ||
      externalFieldGeometryParameters != other.externalFieldGeometryParameters || temperature != other.temperature ||
      // Whether a cut-off follows the box is part of the Hamiltonian: an automatic cut-off and an explicit one of
      // the value it has at this moment are the same interaction in this box only, and differ after the next
      // volume move. The flags were not compared, so the replica exchange of an NPT run took two such force
      // fields for one Hamiltonian ('sameHamiltonian' sets the cut-offs equal only where both are automatic).
      cutOffFrameworkVDWAutomatic != other.cutOffFrameworkVDWAutomatic ||
      cutOffMoleculeVDWAutomatic != other.cutOffMoleculeVDWAutomatic ||
      cutOffCoulombAutomatic != other.cutOffCoulombAutomatic)
  {
    return false;
  }
  for (std::size_t idx = 0; idx < data14.size(); idx++)
  {
    if (data14[idx] != other.data14[idx]) return false;
  }
  for (std::size_t idx = 0; idx < shiftPotentials.size(); idx++)
  {
    if (shiftPotentials[idx] != other.shiftPotentials[idx] || tailCorrections[idx] != other.tailCorrections[idx] ||
        data[idx] != other.data[idx])
    {
      return false;
    }
  }
  if (pseudoAtoms.size() != other.pseudoAtoms.size()) return false;
  for (std::size_t idx = 0; idx < pseudoAtoms.size(); ++idx)
  {
    if (!(pseudoAtoms[idx] == other.pseudoAtoms[idx])) return false;
  }
  return true;
}

const std::set<std::string, ForceField::InsensitiveCompare> ForceField::options = {
    "MixingRule",
    "TruncationMethod",
    "SwitchingDistance",
    "CMAPs",
    "TailCorrections",
    "TruncatedPotentialPairs",
    "ShiftedPotentialPairs",
    "TailCorrectionPairs",
    "NoTailCorrectionPairs",
    "CutOff",
    "CutOffVDW",
    "CutOffFrameworkVDW",
    "CutOffMoleculeVDW",
    "CutOffCoulomb",
    "ChargeMethod",
    "ModifiedShiftedForceBeta",
    "PseudoAtoms",
    "SelfInteractions",
    "BinaryInteractions",
    "FrameworkMoleculeAngularMorse",
    "FrameworkMoleculeOrientation",
    "EwaldPrecision",
    "TholeDamping",
    "EwaldParameters",
    "ExternalFieldGridFileName",
    "ExternalFieldPotentialEnergySurface",
    "ExternalFieldCylinderRadius",
    "ExternalFieldRectangularChannelWidth",
    "ExternalFieldRectangularChannelHeight",
    "ExternalPotentialEnergySurfaceOrigin"};

void ForceField::validateInput(const nlohmann::basic_json<nlohmann::raspa_map>& parsed_data)
{
  for (auto& [key, _] : parsed_data.items())
  {
    if (!options.contains(key) && !ForceFieldSettings::isOption(key))
    {
      throw std::runtime_error(std::format("[ForceField Error] : Unknown input '{}'\n", key));
    }
  }
}

ForceField ForceField::makeZeoliteForceField(double rc, bool shifted, bool tailCorrections, bool useEwald)
{
  return ForceField({{"-", false, 0.0, 0.0, 0.0, 0, false},
                     {"Si", true, 28.0855, 2.05, 0.0, 14, false},
                     {"Al", true, 26.982, 2.05, 0.0, 13, false},
                     {"O", true, 15.999, -1.025, 0.0, 8, false},
                     {"Na+", false, 22.98976928, 1.0, 0.0, 11, false},
                     {"Cl-", false, 35.453, -1.0, 0.0, 17, false},
                     {"CH4", false, 16.04246, 0.0, 0.0, 6, false},
                     {"C_co2", false, 12.0, 0.6512, 0.2, 6, false},
                     {"O_co2", false, 15.9994, -0.3256, 0.1, 8, false},
                     {"Ow", false, 15.9996, 0.0, 0.0, 8, false},
                     {"Hw", false, 1.0008, 0.241, 0.0, 1, false},
                     {"Lw", false, 0.0, -0.241, 0.0, 0, false},
                     {"probe-He", false, 4.002602, 0.0, 0.0, 2, false},
                     {"probe-Ar", false, 39.948, 0.0, 0.0, 18, false},
                     {"probe-CH4", false, 16.04246, 0.0, 0.0, 6, false},
                     {"probe-N2", false, 28.0134, 0.0, 0.0, 7, false},

                     // Nitrogen as a molecule rather than as the united-atom probe above: two sites 0.55 Å
                     // either side of a massless one carrying the compensating charge, which is how the
                     // quadrupole is put on it. The pair of them is what a molecule named N2 is built from.
                     {"N_n2", false, 14.00674, -0.405, 0.0, 7, false},
                     {"N_com", false, 0.0, 0.810, 0.0, 0, false},

                     // Oxygen, built the same way, 0.605 Å either side of the centre.
                     {"O_o2", false, 15.9994, -0.091, 0.0, 8, false},
                     {"O_com", false, 0.0, 0.182, 0.0, 0, false},

                     // Hydrogen, which is put together the other way about: the dispersion sits at the
                     // centre and the two ends carry nothing but charge. That is Darkrim and Levesque's
                     // model, and the arrangement is theirs rather than an oversight.
                     {"H_h2", false, 1.00794, 0.468, 0.0, 1, false},
                     {"H_com", false, 0.0, -0.936, 0.0, 0, false},

                     // Nitric oxide, two sites and no dummy: being made of two unlike atoms it can carry a
                     // dipole on the atoms themselves. The charges are small, and over the 1.15 Å bond they
                     // come to 0.159 D, which is the measured dipole.
                     {"N_no", false, 14.00674, 0.0288, 0.0, 7, false},
                     {"O_no", false, 15.9994, -0.0288, 0.0, 8, false}},
                    {{1.0, 1.0},
                     {22.0, 2.30},
                     {22.0, 2.30},
                     {53.0, 3.30},
                     {15.0966, 2.65755},
                     {142.562, 3.51932},
                     {158.5, 3.72},
                     {29.933, 2.745},
                     {85.671, 3.017},
                     {89.633, 3.097},
                     {0.0, 1.0},
                     {0.0, 1.0},
                     {10.9, 2.64},
                     {124.070, 3.38},
                     {158.5, 3.72},
                     // Adsorption-surface nitrogen as in iRASPA (ε/k = 36 K, σ = 3.31 Å), not the
                     // Hirschfelder gas-phase probe. The well-surface calibration for silicalite
                     // (~344 m²/g) is this pair mixed with TraPPE-zeo oxygen.
                     {36.0, 3.31},
                     {38.298, 3.306},  // N_n2, A. Martin-Calvo et al., Phys. Chem. Chem. Phys. 2011, 13, 11165
                     {0.0, 1.0},       // N_com, a charge and nothing else
                     {33.36, 3.024},   // O_o2, A. Martin-Calvo et al., Phys. Chem. Chem. Phys. 2015, 17, 24048
                     {0.0, 1.0},       // O_com, a charge and nothing else
                     {0.0, 1.0},       // H_h2, a charge and nothing else
                     {36.7, 2.958},    // H_com, F. Darkrim and D. Levesque, J. Chem. Phys. 1998, 109, 4981
                     {79.5, 3.014},    // N_no, COMPASS, as used for NO in nanoporous solids
                     {96.9, 2.875}},   // O_no, likewise
                    ForceField::MixingRule::Lorentz_Berthelot, rc, rc, rc, shifted, tailCorrections, useEwald);
}

// The default charge centres of Wilmer and Snurr's EQeq (chargecenters.dat), by element symbol; elements not
// listed start from a neutral atom. They stay within the measured ionization energies of each element (Ba 1, Hf 3,
// Pt 1, Au 1, none for Ta to Ir).
std::int64_t ForceField::defaultOxidationState(const std::string& element)
{
  static const std::map<std::string, std::int64_t> chargeCentres{
      {"Li", 1}, {"Be", 2}, {"Na", 1}, {"Mg", 2}, {"Al", 3}, {"K", 1},  {"Ca", 2}, {"Sc", 3}, {"Ti", 4}, {"V", 4},
      {"Cr", 3}, {"Mn", 2}, {"Fe", 2}, {"Co", 2}, {"Ni", 2}, {"Cu", 2}, {"Zn", 2}, {"Ga", 3}, {"Rb", 1}, {"Sr", 2},
      {"Y", 3},  {"Zr", 4}, {"Nb", 4}, {"Mo", 4}, {"Tc", 2}, {"Ru", 2}, {"Rh", 2}, {"Pd", 2}, {"Ag", 1}, {"Cd", 2},
      {"In", 3}, {"Sn", 2}, {"Cs", 1}, {"Ba", 1}, {"La", 2}, {"Ce", 3}, {"Pr", 3}, {"Nd", 1}, {"Pm", 1}, {"Sm", 1},
      {"Eu", 1}, {"Gd", 1}, {"Tb", 1}, {"Dy", 1}, {"Ho", 1}, {"Er", 1}, {"Tm", 2}, {"Yb", 2}, {"Lu", 1}, {"Hf", 3},
      {"Pt", 1}, {"Au", 1}, {"Hg", 1}, {"Tl", 1}, {"Pb", 2}, {"Bi", 3}};
  const auto it = chargeCentres.find(element);
  return it == chargeCentres.end() ? 0 : it->second;
}

// The pseudo-atoms of the metal-organic framework force field, one per element, before the charge centres are set.
static ForceField metalOrganicFrameworkForceFieldWithoutChargeCentres(double rc, bool shifted, bool tailCorrections,
                                                                      bool useEwald)
{
  return ForceField({{"-", false, 0.0, 0.0, 0.0, 0, false},
                     {"H", true, 1.00794, 0.0, 0.0, 1, false},        //   1
                     {"He", true, 4.002602, 0.0, 0.0, 2, false},      //   2
                     {"Li", true, 6.9421, 0.0, 0.0, 3, false},        //   3
                     {"Be", true, 9.012182, 0.0, 0.0, 4, false},      //   4
                     {"B", true, 10.811, 0.0, 0.0, 5, false},         //   5
                     {"C", true, 12.0107, 0.0, 0.0, 6, false},        //   6
                     {"N", true, 14.0067, 0.0, 0.0, 7, false},        //   7
                     {"O", true, 15.9994, 0.0, 0.0, 8, false},        //   8
                     {"F", true, 18.9984032, 0.0, 0.0, 9, false},     //   9
                     {"Ne", true, 20.1797, 0.0, 0.0, 10, false},      //  10
                     {"Na", true, 22.98976928, 0.0, 0.0, 11, false},  //  11
                     {"Mg", true, 24.305, 0.0, 0.0, 12, false},       //  12
                     {"Al", true, 26.9815386, 0.0, 0.0, 13, false},   //  13
                     {"Si", true, 28.0855, 0.0, 0.0, 14, false},      //  14
                     {"P", true, 30.973762, 0.0, 0.0, 15, false},     //  15
                     {"S", true, 32.065, 0.0, 0.0, 16, false},        //  16
                     {"Cl", true, 35.453, 0.0, 0.0, 17, false},       //  17
                     {"Ar", true, 39.948, 0.0, 0.0, 18, false},       //  18
                     {"K", true, 39.0983, 0.0, 0.0, 19, false},       //  19
                     {"Ca", true, 40.078, 0.0, 0.0, 20, false},       //  20
                     {"Sc", true, 44.955912, 0.0, 0.0, 21, false},    //  21
                     {"Ti", true, 47.867, 0.0, 0.0, 22, false},       //  22
                     {"V", true, 50.9415, 0.0, 0.0, 23, false},       //  23
                     {"Cr", true, 51.9961, 0.0, 0.0, 24, false},      //  24
                     {"Mn", true, 54.938045, 0.0, 0.0, 25, false},    //  25
                     {"Fe", true, 55.845, 0.0, 0.0, 26, false},       //  26
                     {"Co", true, 58.933195, 0.0, 0.0, 27, false},    //  27
                     {"Ni", true, 58.6934, 0.0, 0.0, 28, false},      //  28
                     {"Cu", true, 63.546, 0.0, 0.0, 29, false},       //  29
                     {"Zn", true, 65.38, 0.0, 0.0, 30, false},        //  30
                     {"Ga", true, 69.723, 0.0, 0.0, 31, false},       //  31
                     {"Ge", true, 72.64, 0.0, 0.0, 32, false},        //  32
                     {"As", true, 74.9216, 0.0, 0.0, 33, false},      //  33
                     {"Se", true, 78.96, 0.0, 0.0, 34, false},        //  34
                     {"Br", true, 79.904, 0.0, 0.0, 35, false},       //  35
                     {"Kr", true, 83.798, 0.0, 0.0, 36, false},       //  36
                     {"Rb", true, 85.4678, 0.0, 0.0, 37, false},      //  37
                     {"Sr", true, 87.62, 0.0, 0.0, 38, false},        //  38
                     {"Y", true, 88.90585, 0.0, 0.0, 39, false},      //  39
                     {"Zr", true, 91.224, 0.0, 0.0, 40, false},       //  40
                     {"Nb", true, 92.90638, 0.0, 0.0, 41, false},     //  41
                     {"Mo", true, 95.96, 0.0, 0.0, 42, false},        //  42
                     {"Tc", true, 98.0, 0.0, 0.0, 43, false},         //  43
                     {"Ru", true, 101.07, 0.0, 0.0, 44, false},       //  44
                     {"Rh", true, 102.9055, 0.0, 0.0, 45, false},    //  45
                     {"Pd", true, 106.42, 0.0, 0.0, 46, false},       //  46
                     {"Ag", true, 107.8682, 0.0, 0.0, 47, false},     //  47
                     {"Cd", true, 112.411, 0.0, 0.0, 48, false},      //  48
                     {"In", true, 114.818, 0.0, 0.0, 49, false},      //  49
                     {"Sn", true, 118.71, 0.0, 0.0, 50, false},       //  50
                     {"Sb", true, 121.76, 0.0, 0.0, 51, false},       //  51
                     {"Te", true, 127.6, 0.0, 0.0, 52, false},        //  52
                     {"I", true, 126.90447, 0.0, 0.0, 53, false},     //  53
                     {"Xe", true, 131.293, 0.0, 0.0, 54, false},      //  54
                     {"Cs", true, 132.9054519, 0.0, 0.0, 55, false},  //  55
                     {"Ba", true, 137.327, 0.0, 0.0, 56, false},      //  56
                     {"La", true, 138.90547, 0.0, 0.0, 57, false},    //  57
                     {"Ce", true, 140.116, 0.0, 0.0, 58, false},      //  58
                     {"Pr", true, 140.90765, 0.0, 0.0, 59, false},    //  59
                     {"Nd", true, 144.242, 0.0, 0.0, 60, false},      //  60
                     {"Pm", true, 145.0, 0.0, 0.0, 61, false},        //  61
                     {"Sm", true, 150.36, 0.0, 0.0, 62, false},       //  62
                     {"Eu", true, 151.964, 0.0, 0.0, 63, false},      //  63
                     {"Gd", true, 157.25, 0.0, 0.0, 64, false},       //  64
                     {"Tb", true, 158.92535, 0.0, 0.0, 65, false},    //  65
                     {"Dy", true, 162.5, 0.0, 0.0, 66, false},        //  66
                     {"Ho", true, 164.93032, 0.0, 0.0, 67, false},    //  67
                     {"Er", true, 167.259, 0.0, 0.0, 68, false},      //  68
                     {"Tm", true, 168.93421, 0.0, 0.0, 69, false},    //  69
                     {"Yb", true, 173.054, 0.0, 0.0, 70, false},      //  70
                     {"Lu", true, 174.9668, 0.0, 0.0, 71, false},     //  71
                     {"Hf", true, 178.49, 0.0, 0.0, 72, false},       //  72
                     {"Ta", true, 180.94788, 0.0, 0.0, 73, false},    //  73
                     {"W", true, 183.84, 0.0, 0.0, 74, false},        //  74
                     {"Re", true, 186.207, 0.0, 0.0, 75, false},      //  75
                     {"Os", true, 190.23, 0.0, 0.0, 76, false},       //  76
                     {"Ir", true, 192.217, 0.0, 0.0, 77, false},      //  77
                     {"Pt", true, 195.084, 0.0, 0.0, 78, false},      //  78
                     {"Au", true, 196.966569, 0.0, 0.0, 79, false},   //  79
                     {"Hg", true, 200.59, 0.0, 0.0, 80, false},       //  80
                     {"Tl", true, 204.3833, 0.0, 0.0, 81, false},     //  81
                     {"Pb", true, 207.2, 0.0, 0.0, 82, false},        //  82
                     {"Bi", true, 208.9804, 0.0, 0.0, 83, false},     //  83
                     {"Po", true, 210.0, 0.0, 0.0, 84, false},        //  84
                     {"At", true, 210.8, 0.0, 0.0, 85, false},        //  85
                     {"Rn", true, 222.0, 0.0, 0.0, 86, false},        //  86
                     {"Fr", true, 223.0, 0.0, 0.0, 87, false},        //  87
                     {"Ra", true, 226.0, 0.0, 0.0, 88, false},        //  88
                     {"Ac", true, 227.0, 0.0, 0.0, 89, false},        //  89
                     {"Th", true, 232.03806, 0.0, 0.0, 90, false},    //  90
                     {"Pa", true, 231.03588, 0.0, 0.0, 91, false},    //  91
                     {"U", true, 238.02891, 0.0, 0.0, 92, false},     //  92
                     {"Np", true, 237.0, 0.0, 0.0, 93, false},        //  93
                     {"Pu", true, 244.0, 0.0, 0.0, 94, false},        //  94
                     {"Am", true, 243.0, 0.0, 0.0, 95, false},        //  95
                     {"Cm", true, 247.0, 0.0, 0.0, 96, false},        //  96
                     {"Bk", true, 247.0, 0.0, 0.0, 97, false},        //  97
                     {"Cf", true, 251.0, 0.0, 0.0, 98, false},        //  98
                     {"Es", true, 252.0, 0.0, 0.0, 99, false},        //  99
                     {"Fm", true, 257.0, 0.0, 0.0, 100, false},       // 100
                     {"Md", true, 258.0, 0.0, 0.0, 101, false},       // 101
                     {"No", true, 259.0, 0.0, 0.0, 102, false},       // 102
                     {"Lr", true, 262.0, 0.0, 0.0, 103, false},       // 103
                     {"Rf", true, 261.0, 0.0, 0.0, 104, false},       // 104
                     {"Db", true, 268.0, 0.0, 0.0, 105, false},       // 105
                     {"Sg", true, 269.0, 0.0, 0.0, 106, false},       // 106
                     {"Bh", true, 270.0, 0.0, 0.0, 107, false},       // 107
                     {"Hs", true, 269.0, 0.0, 0.0, 108, false},       // 108
                     {"Mt", true, 278.0, 0.0, 0.0, 109, false},       // 109
                     {"Ds", true, 281.0, 0.0, 0.0, 110, false},       // 110
                     {"Rg", true, 281.0, 0.0, 0.0, 111, false},       // 111
                     {"Cn", true, 285.0, 0.0, 0.0, 112, false},       // 112
                     {"Nh", true, 286.0, 0.0, 0.0, 113, false},       // 113
                     {"Fl", true, 289.0, 0.0, 0.0, 114, false},       // 114
                     {"Mc", true, 288.0, 0.0, 0.0, 115, false},       // 115
                     {"Lv", true, 293.0, 0.0, 0.0, 116, false},       // 116
                     {"Ts", true, 294.0, 0.0, 0.0, 117, false},       // 117
                     {"Og", true, 294.0, 0.0, 0.0, 118, false},       // 118
                     {"probe-He", false, 4.002602, 0.0, 0.0, 2, false},
                     {"probe-Ar", false, 39.948, 0.0, 0.0, 18, false},
                     {"probe-CH4", false, 16.04246, 0.0, 0.0, 6, false},
                     {"probe-N2", false, 28.0134, 0.0, 0.0, 7, false},
                     {"N_n2", false, 14.00674, -0.405, 0.0, 7, false},
                     {"N_com", false, 0.0, 0.810, 0.0, 0, false}},
                    {{1.0, 1.0},
                     {7.64893, 2.84642},  //   1 "H"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {10.9, 2.64},        //   2 "He"
                     {1.0, 1.0},          //   3 "Li"
                     {42.7736, 2.44552},  //   4 "Be"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {47.8058, 3.58141},  //   5 "B"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {47.8562, 3.47299},  //   6 "C"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {38.9492, 3.26256},  //   7 "N"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {48.1581, 3.03315},  //   8 "O"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {36.4834, 3.0932},   //   9 "F"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {21.1352, 2.88918},  //  10 "Ne"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {1.0, 1.0},          //  11 "Na"
                     {55.8574, 2.69141},  //  12 "Mg"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {155.998, 3.91105},  //  13 "Al"  DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {155.998, 3.80414},  //  14 "Si"  DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {161.03, 3.69723},   //  15 "P"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {173.107, 3.59032},  //  16 "S"   DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {142.562, 3.51932},  //  17 "Cl"  DREIDING S.L. Mayo et al., J. Phys. Chem. 1990, 94, 8897-8909.
                     {1.0, 1.0},          //  18 "Ar"
                     {1.0, 1.0},          //  19 "K"
                     {1.0, 1.0},          //  20 "Ca"
                     {9.56117, 2.93551},  //  21 "Sc"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {8.55473, 2.8286},   //  22 "Ti"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {8.05151, 2.80099},  //  23 "V"   UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {7.54829, 2.69319},  //  24 "Cr"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {6.54185, 2.63795},  //  25 "Mn"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {6.54185, 2.5943},   //  26 "Fe"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {7.04507, 2.55866},  //  27 "Co"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {7.54829, 2.52481},  //  28 "Ni"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {2.5161, 3.11369},   //  29 "Cu"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {27.677074, 4.04},   //  30 "Zn"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {208.836, 3.90481},  //  31 "Ga"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {1.0, 1.0},          //  32 "Ge"
                     {1.0, 1.0},          //  33 "As"
                     {1.0, 1.0},          //  34 "Se"
                     {186.191, 3.51905},  //  35 "Br"
                     {1.0, 1.0},          //  36 "Kr"
                     {1.0, 1.0},          //  37 "Rb"
                     {1.0, 1.0},          //  38 "Sr"
                     {1.0, 1.0},          //  39 "Y"
                     {34.7221, 2.78317},  //  40 "Zr"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {1.0, 1.0},          //  41 "Nb"
                     {1.0, 1.0},          //  42 "Mo"
                     {1.0, 1.0},          //  43 "Tc"
                     {1.0, 1.0},          //  44 "Ru"
                     {1.0, 1.0},          //  45 "Rh"
                     {1.0, 1.0},          //  46 "Pd"
                     {18.1159, 2.80455},  //  47 "Ag"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {114.734, 2.53728},  //  48 "Cd"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {301.428, 3.97608},  //  49 "In"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {1.0, 1.0},          //  50 "Sn"
                     {225.946, 3.93777},  //  51 "Sb"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {200.281, 3.98232},  //  52 "Te"  UFF A.K. Rappé et al., J. Am. Chem. Soc. 1992, 114, 10024-10035.
                     {1.0, 1.0},          //  53 "I"
                     {1.0, 1.0},          //  54 "Xe"
                     {1.0, 1.0},          //  55 "Cs"
                     {1.0, 1.0},          //  56 "Ba"
                     {1.0, 1.0},          //  57 "La"
                     {1.0, 1.0},          //  58 "Ce"
                     {1.0, 1.0},          //  59 "Pr"
                     {1.0, 1.0},          //  60 "Nd"
                     {1.0, 1.0},          //  61 "Pm"
                     {1.0, 1.0},          //  62 "Sm"
                     {1.0, 1.0},          //  63 "Eu"
                     {1.0, 1.0},          //  64 "Gd"
                     {1.0, 1.0},          //  65 "Tb"
                     {1.0, 1.0},          //  66 "Dy"
                     {1.0, 1.0},          //  67 "Ho"
                     {1.0, 1.0},          //  68 "Er"
                     {1.0, 1.0},          //  69 "Tm"
                     {1.0, 1.0},          //  70 "Yb"
                     {1.0, 1.0},          //  71 "Lu"
                     {1.0, 1.0},          //  72 "Hf"
                     {1.0, 1.0},          //  73 "Ta"
                     {1.0, 1.0},          //  74 "W"
                     {1.0, 1.0},          //  75 "Re"
                     {1.0, 1.0},          //  76 "Os"
                     {1.0, 1.0},          //  77 "Ir"
                     {1.0, 1.0},          //  78 "Pt"
                     {1.0, 1.0},          //  79 "Au"
                     {1.0, 1.0},          //  80 "Hg"
                     {1.0, 1.0},          //  81 "Tl"
                     {1.0, 1.0},          //  82 "Pb"
                     {1.0, 1.0},          //  83 "Bi"
                     {1.0, 1.0},          //  84 "Po"
                     {1.0, 1.0},          //  85 "At"
                     {1.0, 1.0},          //  86 "Rn"
                     {1.0, 1.0},          //  87 "Fr"
                     {1.0, 1.0},          //  88 "Ra"
                     {1.0, 1.0},          //  89 "Ac"
                     {1.0, 1.0},          //  90 "Th"
                     {1.0, 1.0},          //  91 "Pa"
                     {1.0, 1.0},          //  92 "U"
                     {1.0, 1.0},          //  93 "Np"
                     {1.0, 1.0},          //  94 "Pu"
                     {1.0, 1.0},          //  95 "Am"
                     {1.0, 1.0},          //  96 "Cm"
                     {1.0, 1.0},          //  97 "Bk"
                     {1.0, 1.0},          //  98 "Cf"
                     {1.0, 1.0},          //  99 "Es"
                     {1.0, 1.0},          // 100 "Fm"
                     {1.0, 1.0},          // 101 "Md"
                     {1.0, 1.0},          // 102 "No"
                     {1.0, 1.0},          // 103 "Lr"
                     {1.0, 1.0},          // 104 "Rf"
                     {1.0, 1.0},          // 105 "Db"
                     {1.0, 1.0},          // 106 "Sg"
                     {1.0, 1.0},          // 107 "Bh"
                     {1.0, 1.0},          // 108 "Hs"
                     {1.0, 1.0},          // 109 "Mt"
                     {1.0, 1.0},          // 110 "Ds"
                     {1.0, 1.0},          // 111 "Rg"
                     {1.0, 1.0},          // 112 "Cn"
                     {1.0, 1.0},          // 113 "Nh"
                     {1.0, 1.0},          // 114 "Fl"
                     {1.0, 1.0},          // 115 "Mc"
                     {1.0, 1.0},          // 116 "Lv"
                     {1.0, 1.0},          // 117 "Ts"
                     {1.0, 1.0},          // 118 "Og"
                     {10.9, 2.64},  // probe-He  J.O. Hirschfelder et al., Molecular Theory of Gases and Liquids, Wiley,
                                    // New York, 1954, p. 1114.
                     {124.070, 3.38},  // probe-Ar
                     {158.5, 3.72},    // probe-CH4
                     {91.5, 3.681},    // probe-N2
                     {38.298, 3.306},  // N_n2, A. Martin-Calvo et al., Phys. Chem. Chem. Phys. 2011, 13, 11165
                     {0.0, 1.0}},      // N_com, a charge and nothing else
                    ForceField::MixingRule::Lorentz_Berthelot, rc, rc, rc, shifted, tailCorrections, useEwald);
}

ForceField ForceField::makeMetalOrganicFrameworkForceField(double rc, bool shifted, bool tailCorrections, bool useEwald)
{
  ForceField forceField = metalOrganicFrameworkForceFieldWithoutChargeCentres(rc, shifted, tailCorrections, useEwald);
  // the default charge centres of Wilmer and Snurr's EQeq (chargecenters.dat): the oxidation state the charge
  // equilibration starts a metal from. They used to be left at zero for every element, which makes a Zn or Cu
  // centre as hard as a neutral atom and gives other charges than EQeq.
  for (PseudoAtom& pseudoAtom : forceField.pseudoAtoms)
  {
    pseudoAtom.oxidationState = ForceField::defaultOxidationState(pseudoAtom.name);
  }
  return forceField;
}

ForceField ForceField::makeZeoPlusPlusForceField(double rc, bool shifted, bool tailCorrections, bool useEwald)
{
  return ForceField(
      {{"-", false, 0.0, 0.0, 0.0, 0, false},
       {"H", false, 1.00794, 0.0, 0.0, 1, false},
       {"D", false, 2.01410178, 0.0, 0.0, 1, false},
       {"He", false, 4.002602, 0.0, 0.0, 2, false},
       {"Li", false, 6.9421, 0.0, 0.0, 3, false},
       {"Be", false, 9.012182, 0.0, 0.0, 4, false},
       {"B", false, 10.811, 0.0, 0.0, 5, false},
       {"C", false, 12.0107, 0.0, 0.0, 6, false},
       {"N", false, 14.0067, 0.0, 0.0, 7, false},
       {"O", false, 15.9994, 0.0, 0.0, 8, false},
       {"F", false, 18.9984032, 0.0, 0.0, 9, false},
       {"Ne", false, 20.1797, 0.0, 0.0, 10, false},
       {"Na", false, 22.98976928, 0.0, 0.0, 11, false},
       {"Mg", false, 24.305, 0.0, 0.0, 12, false},
       {"Al", false, 26.9815386, 0.0, 0.0, 13, false},
       {"Si", false, 28.0855, 0.0, 0.0, 14, false},
       {"P", false, 30.973762, 0.0, 0.0, 15, false},
       {"S", false, 32.065, 0.0, 0.0, 16, false},
       {"Cl", false, 35.453, 0.0, 0.0, 17, false},
       {"Ar", false, 39.948, 0.0, 0.0, 18, false},
       {"K", false, 39.0983, 0.0, 0.0, 19, false},
       {"Ca", false, 40.078, 0.0, 0.0, 20, false},
       {"Sc", false, 44.955912, 0.0, 0.0, 21, false},
       {"Ti", false, 47.867, 0.0, 0.0, 22, false},
       {"V", false, 50.9415, 0.0, 0.0, 23, false},
       {"Cr", false, 51.9961, 0.0, 0.0, 24, false},
       {"Mn", false, 54.938045, 0.0, 0.0, 25, false},
       {"Fe", false, 55.845, 0.0, 0.0, 26, false},
       {"Co", false, 58.933195, 0.0, 0.0, 27, false},
       {"Ni", false, 58.6934, 0.0, 0.0, 28, false},
       {"Cu", false, 63.546, 0.0, 0.0, 29, false},
       {"Zn", false, 65.38, 0.0, 0.0, 30, false},
       {"Ga", false, 69.723, 0.0, 0.0, 31, false},
       {"Ge", false, 72.64, 0.0, 0.0, 32, false},
       {"As", false, 74.9216, 0.0, 0.0, 33, false},
       {"Se", false, 78.96, 0.0, 0.0, 34, false},
       {"Br", false, 79.904, 0.0, 0.0, 35, false},
       {"Kr", false, 83.798, 0.0, 0.0, 36, false},
       {"Rb", false, 85.4678, 0.0, 0.0, 37, false},
       {"Sr", false, 87.62, 0.0, 0.0, 38, false},
       {"Y", false, 88.90585, 0.0, 0.0, 39, false},
       {"Zr", false, 91.224, 0.0, 0.0, 40, false},
       {"Nb", false, 92.90638, 0.0, 0.0, 41, false},
       {"Mo", false, 95.96, 0.0, 0.0, 42, false},
       {"Tc", false, 98.0, 0.0, 0.0, 43, false},
       {"Ru", false, 101.07, 0.0, 0.0, 44, false},
       {"Rh", false, 102.9055, 0.0, 0.0, 45, false},
       {"Pd", false, 106.42, 0.0, 0.0, 46, false},
       {"Ag", false, 107.8682, 0.0, 0.0, 47, false},
       {"Cd", false, 112.411, 0.0, 0.0, 48, false},
       {"In", false, 114.818, 0.0, 0.0, 49, false},
       {"Sn", false, 118.71, 0.0, 0.0, 50, false},
       {"Sb", false, 121.76, 0.0, 0.0, 51, false},
       {"Te", false, 127.6, 0.0, 0.0, 52, false},
       {"I", false, 126.90447, 0.0, 0.0, 53, false},
       {"Xe", false, 131.293, 0.0, 0.0, 54, false},
       {"Cs", false, 132.9054519, 0.0, 0.0, 55, false},
       {"Ba", false, 137.327, 0.0, 0.0, 56, false},
       {"La", false, 138.90547, 0.0, 0.0, 57, false},
       {"Ce", false, 140.116, 0.0, 0.0, 58, false},
       {"Pr", false, 140.90765, 0.0, 0.0, 59, false},
       {"Nd", false, 144.242, 0.0, 0.0, 60, false},
       {"Pm", false, 145.0, 0.0, 0.0, 61, false},
       {"Sm", false, 150.36, 0.0, 0.0, 62, false},
       {"Eu", false, 151.964, 0.0, 0.0, 63, false},
       {"Gd", false, 157.25, 0.0, 0.0, 64, false},
       {"Tb", false, 158.92535, 0.0, 0.0, 65, false},
       {"Dy", false, 162.5, 0.0, 0.0, 66, false},
       {"Ho", false, 164.93032, 0.0, 0.0, 67, false},
       {"Er", false, 167.259, 0.0, 0.0, 68, false},
       {"Tm", false, 168.93421, 0.0, 0.0, 69, false},
       {"Yb", false, 173.054, 0.0, 0.0, 70, false},
       {"Lu", false, 174.9668, 0.0, 0.0, 71, false},
       {"Hf", false, 178.49, 0.0, 0.0, 72, false},
       {"Ta", false, 180.94788, 0.0, 0.0, 73, false},
       {"W", false, 183.84, 0.0, 0.0, 74, false},
       {"Re", false, 186.207, 0.0, 0.0, 75, false},
       {"Os", false, 190.23, 0.0, 0.0, 76, false},
       {"Ir", false, 192.217, 0.0, 0.0, 77, false},
       {"Pt", false, 195.084, 0.0, 0.0, 78, false},
       {"Au", false, 196.966569, 0.0, 0.0, 79, false},
       {"Hg", false, 200.59, 0.0, 0.0, 80, false},
       {"Tl", false, 204.3833, 0.0, 0.0, 81, false},
       {"Pb", false, 207.2, 0.0, 0.0, 82, false},
       {"Bi", false, 208.9804, 0.0, 0.0, 83, false},
       {"Po", false, 210.0, 0.0, 0.0, 84, false},
       {"At", false, 210.8, 0.0, 0.0, 85, false},
       {"Rn", false, 222.0, 0.0, 0.0, 86, false},
       {"Fr", false, 223.0, 0.0, 0.0, 87, false},
       {"Ra", false, 226.0, 0.0, 0.0, 88, false},
       {"Ac", false, 227.0, 0.0, 0.0, 89, false},
       {"Th", false, 232.03806, 0.0, 0.0, 90, false},
       {"Pa", false, 231.03588, 0.0, 0.0, 91, false},
       {"U", false, 238.02891, 0.0, 0.0, 92, false},
       {"Np", false, 237.0, 0.0, 0.0, 93, false},
       {"Pu", false, 244.0, 0.0, 0.0, 94, false},
       {"Am", false, 243.0, 0.0, 0.0, 95, false},
       {"Cm", false, 247.0, 0.0, 0.0, 96, false},
       {"Bk", false, 247.0, 0.0, 0.0, 97, false},
       {"Cf", false, 251.0, 0.0, 0.0, 98, false},
       {"Es", false, 252.0, 0.0, 0.0, 99, false},
       {"Fm", false, 257.0, 0.0, 0.0, 100, false},
       {"Md", false, 258.0, 0.0, 0.0, 101, false},
       {"No", false, 259.0, 0.0, 0.0, 102, false},
       {"Lr", false, 262.0, 0.0, 0.0, 103, false},
       {"Rf", false, 261.0, 0.0, 0.0, 104, false},
       {"Db", false, 268.0, 0.0, 0.0, 105, false},
       {"Sg", false, 269.0, 0.0, 0.0, 106, false},
       {"Bh", false, 270.0, 0.0, 0.0, 107, false},
       {"Hs", false, 269.0, 0.0, 0.0, 108, false},
       {"Mt", false, 278.0, 0.0, 0.0, 109, false},
       {"Ds", false, 281.0, 0.0, 0.0, 110, false},
       // The probes of the other force fields, unchanged. What this set substitutes is the radii of the atoms
       // of a framework, and a probe is not one of those: it is the molecule the framework is measured with,
       // and its size is its own whichever table the framework's radii were read from.
       {"probe-He", false, 4.002602, 0.0, 0.0, 2, false},
       {"probe-Ar", false, 39.948, 0.0, 0.0, 18, false},
       {"probe-CH4", false, 16.04246, 0.0, 0.0, 6, false},
       {"probe-N2", false, 28.0134, 0.0, 0.0, 7, false}},
      {{1.0, 2.0 * 1.00},  // custom
       {1.0, 2.0 * 1.09}, {1.0, 2.0 * 1.09}, {1.0, 2.0 * 1.40}, {1.0, 2.0 * 1.82}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 1.70}, {1.0, 2.0 * 1.55}, {1.0, 2.0 * 1.52}, {1.0, 2.0 * 1.47}, {1.0, 2.0 * 1.54}, {1.0, 2.0 * 2.27},
       {1.0, 2.0 * 1.73}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.10}, {1.0, 2.0 * 1.80}, {1.0, 2.0 * 1.80}, {1.0, 2.0 * 1.75},
       {1.0, 2.0 * 1.88}, {1.0, 2.0 * 2.75}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 1.63}, {1.0, 2.0 * 1.40},
       {1.0, 2.0 * 1.39}, {1.0, 2.0 * 1.87}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 1.85}, {1.0, 2.0 * 1.90}, {1.0, 2.0 * 1.85},
       {1.0, 2.0 * 2.02}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 1.63}, {1.0, 2.0 * 1.72},
       {1.0, 2.0 * 1.58}, {1.0, 2.0 * 1.93}, {1.0, 2.0 * 2.17}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.06}, {1.0, 2.0 * 1.98},
       {1.0, 2.0 * 2.16}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 1.72}, {1.0, 2.0 * 1.66}, {1.0, 2.0 * 1.55}, {1.0, 2.0 * 1.96}, {1.0, 2.0 * 2.02}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 1.86}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00}, {1.0, 2.0 * 2.00},
       {10.9, 2.64},      // probe-He
       {124.070, 3.38},   // probe-Ar
       {158.5, 3.72},     // probe-CH4
       {91.5, 3.681}},    // probe-N2
      ForceField::MixingRule::Lorentz_Berthelot, rc, rc, rc, shifted, tailCorrections, useEwald);
}
