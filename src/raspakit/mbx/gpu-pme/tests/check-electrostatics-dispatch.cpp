// No CUDA, helPME or MBX installation required.
#include "../electrostatics_dispatch.h"

using raspa_mbx::electrostaticsCapabilities;
using raspa_mbx::modelTraits;

constexpr auto water = electrostaticsCapabilities(modelTraits("h2o"), 512, false);
constexpr auto co2 = electrostaticsCapabilities(modelTraits("co2"), 8, true);
constexpr auto cm590 = electrostaticsCapabilities(modelTraits("co2cm590"), 8, true);
static_assert(water.water && water.molecularPCG && water.supportsESP(true) && !water.supportsESP(false));
static_assert(co2.co2 && co2.molecularPCG && co2.supportsESP(true) && !co2.supportsESP(false));
static_assert(cm590.cm590 && cm590.molecularPCG && cm590.supportsESP(false) && !cm590.supportsESP(true));

static_assert(water.defaultPCG() && co2.defaultPCG() && !cm590.defaultPCG());

constexpr bool nativeOnly(raspa_mbx::ModelTraits model, std::size_t count, bool framework)
{
  const auto caps = electrostaticsCapabilities(model, count, framework);
  return !caps.water && !caps.carbonDioxide() && !caps.molecularPCG && !caps.supportsESP(true) &&
         !caps.supportsESP(false);
}

static_assert(nativeOnly({}, 2, false));  // mixture
static_assert(nativeOnly(modelTraits("ch4"), 1, true));
static_assert(nativeOnly(modelTraits("h2o"), 0, false));
static_assert(electrostaticsCapabilities(modelTraits("h2o"), 513, false).water);
static_assert(electrostaticsCapabilities(modelTraits("h2o"), 2048, false).defaultPCG());
static_assert(nativeOnly(modelTraits("h2o"), (INT_MAX - 128) / 12, false));
constexpr auto adsorbed = electrostaticsCapabilities(modelTraits("h2o"), 513, true);
static_assert(adsorbed.water && adsorbed.frameworkWater && adsorbed.molecularPCG && !adsorbed.defaultPCG());
static_assert(!adsorbed.supportsESP(true) && !adsorbed.supportsESP(false));
static_assert(!water.frameworkWater && electrostaticsCapabilities(modelTraits("h2o"), 1, true).frameworkWater);
static_assert(nativeOnly(modelTraits("h2o"), 0, true));
static_assert(nativeOnly({true, false, false, 3, 3}, 2, true));
static_assert(nativeOnly(modelTraits("co2"), 1, false));
static_assert(nativeOnly(modelTraits("co2cm590"), 1, false));
static_assert(nativeOnly(modelTraits("co2cm590"), (INT_MAX - 128) / 12, true));
static_assert(nativeOnly({true, false, false, 3, 3}, 1, false));
static_assert(nativeOnly({false, true, false, 4, 3}, 1, true));
static_assert(nativeOnly({false, false, false, 3, 3}, 1, true));

constexpr auto bulkCo2 = electrostaticsCapabilities(modelTraits("co2"), 8, false, true);
constexpr auto bulkCm590 = electrostaticsCapabilities(modelTraits("co2cm590"), 8, false, true);
static_assert(bulkCo2.co2 && bulkCo2.bulkCO2 && bulkCo2.molecularPCG && bulkCo2.defaultPCG());
static_assert(!bulkCo2.supportsESP(true) && !bulkCo2.supportsESP(false));
static_assert(bulkCm590.cm590 && bulkCm590.bulkCO2 && bulkCm590.molecularPCG && !bulkCm590.defaultPCG());
static_assert(!bulkCm590.supportsESP(true) && !bulkCm590.supportsESP(false));
static_assert(!co2.bulkCO2 && !cm590.bulkCO2 &&
              !electrostaticsCapabilities(modelTraits("h2o"), 8, false, true).bulkCO2);
static_assert(!electrostaticsCapabilities(modelTraits("co2"), 0, false, true).carbonDioxide());
static_assert(!electrostaticsCapabilities(modelTraits("co2"), (INT_MAX - 128) / 12, false, true).carbonDioxide());
static_assert(!electrostaticsCapabilities(modelTraits("ch4"), 8, false, true).carbonDioxide());
