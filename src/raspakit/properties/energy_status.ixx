module;

export module energy_status;

import std;

import archive;
import energy_dudlambda;
import energy_status_intra;
import energy_status_inter;
import component;
import json;

export struct EnergyStatus
{
  // Empty accumulators also participate in restart I/O and arithmetic.
  EnergyStatus() : EnergyStatus(0, 0, 0) {}

  EnergyStatus(std::size_t numberOfExternalFields, std::size_t numberOfFrameworks, std::size_t numberOfComponents)
      : numberOfExternalFields(numberOfExternalFields),
        numberOfFrameworks(numberOfFrameworks),
        numberOfComponents(numberOfComponents),
        totalEnergy(0.0, 0.0),
        intraEnergy({}),
        externalFieldMoleculeEnergy({}),
        frameworkMoleculeEnergy({}),
        interEnergy({}),
        intraComponentEnergies(std::vector<EnergyIntra>(numberOfComponents)),
        externalFieldComponentEnergies(
            std::vector<EnergyInter>(std::max(1uz, numberOfExternalFields) * numberOfComponents)),
        frameworkComponentEnergies(std::vector<EnergyInter>(std::max(1uz, numberOfFrameworks) * numberOfComponents)),
        interComponentEnergies(std::vector<EnergyInter>(numberOfComponents * numberOfComponents)),
        polarizationEnergy(0.0, 0.0),
        crossLinkEnergy(0.0, 0.0),
        frameworkEnergy(0.0, 0.0),
        dUdlambda(0.0),
        translationalKineticEnergy(0.0),
        rotationalKineticEnergy(0.0),
        noseHooverEnergy(0.0)
  {
  }

  inline EnergyInter& externalFieldComponentEnergy(std::size_t compA, std::size_t compB)
  {
    return externalFieldComponentEnergies[compA * numberOfComponents + compB];
  }

  inline EnergyInter& frameworkComponentEnergy(std::size_t compA, std::size_t compB)
  {
    return frameworkComponentEnergies[compA * numberOfComponents + compB];
  }

  inline EnergyInter& componentEnergy(std::size_t compA, std::size_t compB)
  {
    return interComponentEnergies[compA * numberOfComponents + compB];
  }

  EnergyDuDlambda interEnergyComponent(std::size_t compA)
  {
    EnergyDuDlambda sum(0.0, 0.0);
    for (std::size_t i = 0; i < numberOfComponents; i++)
    {
      sum += interComponentEnergies[compA * numberOfComponents + i].totalInter;
    }
    return sum;
  }

  /// Reuse storage between samples, including after a change of topology.
  void reset(std::size_t fields, std::size_t frameworks, std::size_t components)
  {
    numberOfExternalFields = fields;
    numberOfFrameworks = frameworks;
    numberOfComponents = components;
    intraComponentEnergies.resize(components);
    externalFieldComponentEnergies.resize(std::max(1uz, fields) * components);
    frameworkComponentEnergies.resize(std::max(1uz, frameworks) * components);
    interComponentEnergies.resize(components * components);
    zero();
  }

  void zero()
  {
    totalEnergy = EnergyDuDlambda(0.0, 0.0);
    polarizationEnergy = EnergyDuDlambda(0.0, 0.0);
    mbxEnergy = EnergyDuDlambda(0.0, 0.0);
    phastMBD = EnergyDuDlambda(0.0, 0.0);
    crossLinkEnergy = EnergyDuDlambda(0.0, 0.0);
    frameworkEnergy = EnergyDuDlambda(0.0, 0.0);
    dUdlambda = 0.0;
    translationalKineticEnergy = 0.0;
    rotationalKineticEnergy = 0.0;
    noseHooverEnergy = 0.0;
    intraEnergy.zero();
    externalFieldMoleculeEnergy.zero();
    frameworkMoleculeEnergy.zero();
    interEnergy.zero();
    std::fill(intraComponentEnergies.begin(), intraComponentEnergies.end(), EnergyIntra());
    std::fill(externalFieldComponentEnergies.begin(), externalFieldComponentEnergies.end(), EnergyInter());
    std::fill(frameworkComponentEnergies.begin(), frameworkComponentEnergies.end(), EnergyInter());
    std::fill(interComponentEnergies.begin(), interComponentEnergies.end(), EnergyInter());
  }

  void sumTotal()
  {
    intraEnergy.zero();
    externalFieldMoleculeEnergy.zero();
    frameworkMoleculeEnergy.zero();
    interEnergy.zero();
    for (std::size_t i = 0; i < this->intraComponentEnergies.size(); ++i)
    {
      intraEnergy += intraComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->externalFieldComponentEnergies.size(); ++i)
    {
      externalFieldComponentEnergies[i].sumTotal();
      externalFieldMoleculeEnergy += externalFieldComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->frameworkComponentEnergies.size(); ++i)
    {
      frameworkComponentEnergies[i].sumTotal();
      frameworkMoleculeEnergy += frameworkComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->interComponentEnergies.size(); ++i)
    {
      interComponentEnergies[i].sumTotal();
      interEnergy += interComponentEnergies[i];
    }
    totalEnergy = intraEnergy.total() + externalFieldMoleculeEnergy.total() + frameworkMoleculeEnergy.total() +
                  interEnergy.total() + mbxEnergy + phastMBD + polarizationEnergy + crossLinkEnergy + frameworkEnergy;
  }

  std::string printEnergyStatus(const std::vector<Component>& components, const std::string& label);

  inline EnergyStatus& operator+=(const EnergyStatus& b)
  {
    totalEnergy += b.totalEnergy;
    polarizationEnergy += b.polarizationEnergy;
    mbxEnergy += b.mbxEnergy;
    phastMBD += b.phastMBD;
    crossLinkEnergy += b.crossLinkEnergy;
    frameworkEnergy += b.frameworkEnergy;
    dUdlambda += b.dUdlambda;
    translationalKineticEnergy += b.translationalKineticEnergy;
    rotationalKineticEnergy += b.rotationalKineticEnergy;
    noseHooverEnergy += b.noseHooverEnergy;
    intraEnergy += b.intraEnergy;
    externalFieldMoleculeEnergy += b.externalFieldMoleculeEnergy;
    frameworkMoleculeEnergy += b.frameworkMoleculeEnergy;
    interEnergy += b.interEnergy;
    for (std::size_t i = 0; i < this->intraComponentEnergies.size(); ++i)
    {
      intraComponentEnergies[i] += b.intraComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->externalFieldComponentEnergies.size(); ++i)
    {
      externalFieldComponentEnergies[i] += b.externalFieldComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->frameworkComponentEnergies.size(); ++i)
    {
      frameworkComponentEnergies[i] += b.frameworkComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->interComponentEnergies.size(); ++i)
    {
      interComponentEnergies[i] += b.interComponentEnergies[i];
    }

    return *this;
  }

  inline EnergyStatus& operator-=(const EnergyStatus& b)
  {
    totalEnergy -= b.totalEnergy;
    polarizationEnergy -= b.polarizationEnergy;
    mbxEnergy -= b.mbxEnergy;
    phastMBD -= b.phastMBD;
    crossLinkEnergy -= b.crossLinkEnergy;
    frameworkEnergy -= b.frameworkEnergy;
    dUdlambda -= b.dUdlambda;
    translationalKineticEnergy -= b.translationalKineticEnergy;
    rotationalKineticEnergy -= b.rotationalKineticEnergy;
    noseHooverEnergy -= b.noseHooverEnergy;
    intraEnergy -= b.intraEnergy;
    externalFieldMoleculeEnergy -= b.externalFieldMoleculeEnergy;
    frameworkMoleculeEnergy -= b.frameworkMoleculeEnergy;
    interEnergy -= b.interEnergy;
    for (std::size_t i = 0; i < this->intraComponentEnergies.size(); ++i)
    {
      intraComponentEnergies[i] -= b.intraComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->externalFieldComponentEnergies.size(); ++i)
    {
      externalFieldComponentEnergies[i] -= b.externalFieldComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->frameworkComponentEnergies.size(); ++i)
    {
      frameworkComponentEnergies[i] -= b.frameworkComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->interComponentEnergies.size(); ++i)
    {
      interComponentEnergies[i] -= b.interComponentEnergies[i];
    }

    return *this;
  }

  inline EnergyStatus operator-() const
  {
    EnergyStatus v(numberOfExternalFields, numberOfFrameworks, numberOfComponents);
    v.totalEnergy = -totalEnergy;
    v.polarizationEnergy = -polarizationEnergy;
    v.mbxEnergy = -mbxEnergy;
    v.phastMBD = -phastMBD;
    v.crossLinkEnergy = -crossLinkEnergy;
    v.frameworkEnergy = -frameworkEnergy;
    v.dUdlambda = -dUdlambda;
    v.translationalKineticEnergy = -translationalKineticEnergy;
    v.rotationalKineticEnergy = -rotationalKineticEnergy;
    v.noseHooverEnergy = -noseHooverEnergy;
    v.intraEnergy = -intraEnergy;
    v.externalFieldMoleculeEnergy = -externalFieldMoleculeEnergy;
    v.frameworkMoleculeEnergy = -frameworkMoleculeEnergy;
    v.interEnergy = -interEnergy;
    for (std::size_t i = 0; i < this->intraComponentEnergies.size(); ++i)
    {
      v.intraComponentEnergies[i] = -intraComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->externalFieldComponentEnergies.size(); ++i)
    {
      v.externalFieldComponentEnergies[i] = -externalFieldComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->frameworkComponentEnergies.size(); ++i)
    {
      v.frameworkComponentEnergies[i] = -frameworkComponentEnergies[i];
    }
    for (std::size_t i = 0; i < this->interComponentEnergies.size(); ++i)
    {
      v.interComponentEnergies[i] = -interComponentEnergies[i];
    }

    return v;
  }

  /// The version of the binary restart: 1 is RASPA 3.1.0, 2 everything added since (the MBX energy and the PHAST
  /// many-body dispersion). One number per release.
  std::uint64_t versionNumber{2};
  std::size_t numberOfExternalFields{};
  std::size_t numberOfFrameworks{};
  std::size_t numberOfComponents{};
  EnergyDuDlambda totalEnergy;
  EnergyIntra intraEnergy;
  EnergyInter externalFieldMoleculeEnergy;
  EnergyInter frameworkMoleculeEnergy;
  EnergyInter interEnergy;
  std::vector<EnergyIntra> intraComponentEnergies;
  std::vector<EnergyInter> externalFieldComponentEnergies;
  std::vector<EnergyInter> frameworkComponentEnergies;
  std::vector<EnergyInter> interComponentEnergies;
  EnergyDuDlambda mbxEnergy{0.0, 0.0};
  EnergyDuDlambda phastMBD{0.0, 0.0};
  EnergyDuDlambda polarizationEnergy;
  /// The cross-link and polymer-link bonds between molecules: their bonded terms and the non-bonded pair
  /// exclusions and intramolecular overrides they bring (RunningEnergy::crossLink with its companions).
  EnergyDuDlambda crossLinkEnergy;
  /// The energy of a framework with mobile atoms with itself: its bonded terms and intra-framework pairs, and the
  /// Ewald terms among its own charges (zero for a rigid framework, whose own energy is a constant left out).
  EnergyDuDlambda frameworkEnergy;
  double dUdlambda{};
  double translationalKineticEnergy{};
  double rotationalKineticEnergy{};
  double noseHooverEnergy{};

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const EnergyStatus& e);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, EnergyStatus& e);

  std::string repr() const;
};

export inline EnergyStatus operator+(const EnergyStatus& a, const EnergyStatus& b)
{
  EnergyStatus m(a.numberOfExternalFields, a.numberOfFrameworks, a.numberOfComponents);
  m.totalEnergy = a.totalEnergy + b.totalEnergy;
  m.polarizationEnergy = a.polarizationEnergy + b.polarizationEnergy;
  m.mbxEnergy = a.mbxEnergy + b.mbxEnergy;
  m.phastMBD = a.phastMBD + b.phastMBD;
  m.crossLinkEnergy = a.crossLinkEnergy + b.crossLinkEnergy;
  m.frameworkEnergy = a.frameworkEnergy + b.frameworkEnergy;
  m.dUdlambda = a.dUdlambda + b.dUdlambda;
  m.translationalKineticEnergy = a.translationalKineticEnergy + b.translationalKineticEnergy;
  m.rotationalKineticEnergy = a.rotationalKineticEnergy + b.rotationalKineticEnergy;
  m.noseHooverEnergy = a.noseHooverEnergy + b.noseHooverEnergy;
  m.intraEnergy = a.intraEnergy + b.intraEnergy;
  m.externalFieldMoleculeEnergy = a.externalFieldMoleculeEnergy + b.externalFieldMoleculeEnergy;
  m.frameworkMoleculeEnergy = a.frameworkMoleculeEnergy + b.frameworkMoleculeEnergy;
  m.interEnergy = a.interEnergy + b.interEnergy;
  for (std::size_t i = 0; i < a.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = a.intraComponentEnergies[i] + b.intraComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = a.externalFieldComponentEnergies[i] + b.externalFieldComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = a.frameworkComponentEnergies[i] + b.frameworkComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = a.interComponentEnergies[i] + b.interComponentEnergies[i];
  }

  return m;
}

export inline EnergyStatus operator-(const EnergyStatus& a, const EnergyStatus& b)
{
  EnergyStatus m(a.numberOfExternalFields, a.numberOfFrameworks, a.numberOfComponents);
  m.totalEnergy = a.totalEnergy - b.totalEnergy;
  m.polarizationEnergy = a.polarizationEnergy - b.polarizationEnergy;
  m.mbxEnergy = a.mbxEnergy - b.mbxEnergy;
  m.phastMBD = a.phastMBD - b.phastMBD;
  m.crossLinkEnergy = a.crossLinkEnergy - b.crossLinkEnergy;
  m.frameworkEnergy = a.frameworkEnergy - b.frameworkEnergy;
  m.dUdlambda = a.dUdlambda - b.dUdlambda;
  m.translationalKineticEnergy = a.translationalKineticEnergy - b.translationalKineticEnergy;
  m.rotationalKineticEnergy = a.rotationalKineticEnergy - b.rotationalKineticEnergy;
  m.noseHooverEnergy = a.noseHooverEnergy - b.noseHooverEnergy;
  m.intraEnergy = a.intraEnergy - b.intraEnergy;
  m.externalFieldMoleculeEnergy = a.externalFieldMoleculeEnergy - b.externalFieldMoleculeEnergy;
  m.frameworkMoleculeEnergy = a.frameworkMoleculeEnergy - b.frameworkMoleculeEnergy;
  m.interEnergy = a.interEnergy - b.interEnergy;
  for (std::size_t i = 0; i < a.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = a.intraComponentEnergies[i] - b.intraComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = a.externalFieldComponentEnergies[i] - b.externalFieldComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = a.frameworkComponentEnergies[i] - b.frameworkComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = a.interComponentEnergies[i] - b.interComponentEnergies[i];
  }

  return m;
}

export inline EnergyStatus operator*(const EnergyStatus& a, const EnergyStatus& b)
{
  EnergyStatus m(a.numberOfExternalFields, a.numberOfFrameworks, a.numberOfComponents);
  m.totalEnergy = a.totalEnergy * b.totalEnergy;
  m.polarizationEnergy = a.polarizationEnergy * b.polarizationEnergy;
  m.mbxEnergy = a.mbxEnergy * b.mbxEnergy;
  m.phastMBD = a.phastMBD * b.phastMBD;
  m.crossLinkEnergy = a.crossLinkEnergy * b.crossLinkEnergy;
  m.frameworkEnergy = a.frameworkEnergy * b.frameworkEnergy;
  m.dUdlambda = a.dUdlambda * b.dUdlambda;
  m.translationalKineticEnergy = a.translationalKineticEnergy * b.translationalKineticEnergy;
  m.rotationalKineticEnergy = a.rotationalKineticEnergy * b.rotationalKineticEnergy;
  m.noseHooverEnergy = a.noseHooverEnergy * b.noseHooverEnergy;
  m.intraEnergy = a.intraEnergy * b.intraEnergy;
  m.externalFieldMoleculeEnergy = a.externalFieldMoleculeEnergy * b.externalFieldMoleculeEnergy;
  m.frameworkMoleculeEnergy = a.frameworkMoleculeEnergy * b.frameworkMoleculeEnergy;
  m.interEnergy = a.interEnergy * b.interEnergy;
  for (std::size_t i = 0; i < a.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = a.intraComponentEnergies[i] * b.intraComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = a.externalFieldComponentEnergies[i] * b.externalFieldComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = a.frameworkComponentEnergies[i] * b.frameworkComponentEnergies[i];
  }
  for (std::size_t i = 0; i < a.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = a.interComponentEnergies[i] * b.interComponentEnergies[i];
  }

  return m;
}

export inline EnergyStatus operator*(const double& a, const EnergyStatus& b)
{
  EnergyStatus m(b.numberOfExternalFields, b.numberOfFrameworks, b.numberOfComponents);
  m.totalEnergy = a * b.totalEnergy;
  m.polarizationEnergy = a * b.polarizationEnergy;
  m.mbxEnergy = a * b.mbxEnergy;
  m.phastMBD = a * b.phastMBD;
  m.crossLinkEnergy = a * b.crossLinkEnergy;
  m.frameworkEnergy = a * b.frameworkEnergy;
  m.dUdlambda = a * b.dUdlambda;
  m.translationalKineticEnergy = a * b.translationalKineticEnergy;
  m.rotationalKineticEnergy = a * b.rotationalKineticEnergy;
  m.noseHooverEnergy = a * b.noseHooverEnergy;
  m.intraEnergy = a * b.intraEnergy;
  m.externalFieldMoleculeEnergy = a * b.externalFieldMoleculeEnergy;
  m.frameworkMoleculeEnergy = a * b.frameworkMoleculeEnergy;
  m.interEnergy = a * b.interEnergy;
  for (std::size_t i = 0; i < b.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = a * b.intraComponentEnergies[i];
  }
  for (std::size_t i = 0; i < b.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = a * b.externalFieldComponentEnergies[i];
  }
  for (std::size_t i = 0; i < b.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = a * b.frameworkComponentEnergies[i];
  }
  for (std::size_t i = 0; i < b.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = a * b.interComponentEnergies[i];
  }

  return m;
}

export inline EnergyStatus operator/(const EnergyStatus& a, const double& b)
{
  EnergyStatus m(a.numberOfExternalFields, a.numberOfFrameworks, a.numberOfComponents);
  m.totalEnergy = a.totalEnergy / b;
  m.polarizationEnergy = a.polarizationEnergy / b;
  m.mbxEnergy = a.mbxEnergy / b;
  m.phastMBD = a.phastMBD / b;
  m.crossLinkEnergy = a.crossLinkEnergy / b;
  m.frameworkEnergy = a.frameworkEnergy / b;
  m.dUdlambda = a.dUdlambda / b;
  m.translationalKineticEnergy = a.translationalKineticEnergy / b;
  m.rotationalKineticEnergy = a.rotationalKineticEnergy / b;
  m.noseHooverEnergy = a.noseHooverEnergy / b;
  m.intraEnergy = a.intraEnergy / b;
  m.externalFieldMoleculeEnergy = a.externalFieldMoleculeEnergy / b;
  m.frameworkMoleculeEnergy = a.frameworkMoleculeEnergy / b;
  m.interEnergy = a.interEnergy / b;
  for (std::size_t i = 0; i < a.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = a.intraComponentEnergies[i] / b;
  }
  for (std::size_t i = 0; i < a.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = a.externalFieldComponentEnergies[i] / b;
  }
  for (std::size_t i = 0; i < a.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = a.frameworkComponentEnergies[i] / b;
  }
  for (std::size_t i = 0; i < a.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = a.interComponentEnergies[i] / b;
  }

  return m;
}

export inline EnergyStatus sqrt(const EnergyStatus& a)
{
  EnergyStatus m(a.numberOfExternalFields, a.numberOfFrameworks, a.numberOfComponents);
  m.totalEnergy = sqrt(a.totalEnergy);
  m.polarizationEnergy = sqrt(a.polarizationEnergy);
  m.mbxEnergy = sqrt(a.mbxEnergy);
  m.phastMBD = sqrt(a.phastMBD);
  m.crossLinkEnergy = sqrt(a.crossLinkEnergy);
  m.frameworkEnergy = sqrt(a.frameworkEnergy);
  m.dUdlambda = std::sqrt(a.dUdlambda);
  m.translationalKineticEnergy = std::sqrt(a.translationalKineticEnergy);
  m.rotationalKineticEnergy = std::sqrt(a.rotationalKineticEnergy);
  m.noseHooverEnergy = std::sqrt(a.noseHooverEnergy);
  m.intraEnergy = sqrt(a.intraEnergy);
  m.externalFieldMoleculeEnergy = sqrt(a.externalFieldMoleculeEnergy);
  m.frameworkMoleculeEnergy = sqrt(a.frameworkMoleculeEnergy);
  m.interEnergy = sqrt(a.interEnergy);
  for (std::size_t i = 0; i < a.intraComponentEnergies.size(); ++i)
  {
    m.intraComponentEnergies[i] = sqrt(a.intraComponentEnergies[i]);
  }
  for (std::size_t i = 0; i < a.externalFieldComponentEnergies.size(); ++i)
  {
    m.externalFieldComponentEnergies[i] = sqrt(a.externalFieldComponentEnergies[i]);
  }
  for (std::size_t i = 0; i < a.frameworkComponentEnergies.size(); ++i)
  {
    m.frameworkComponentEnergies[i] = sqrt(a.frameworkComponentEnergies[i]);
  }
  for (std::size_t i = 0; i < a.interComponentEnergies.size(); ++i)
  {
    m.interComponentEnergies[i] = sqrt(a.interComponentEnergies[i]);
  }

  return m;
}
