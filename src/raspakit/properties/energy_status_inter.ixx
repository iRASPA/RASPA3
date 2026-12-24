module;

export module energy_status_inter;

import std;

import archive;
import energy_dudlambda;

export struct EnergyInter
{
  std::uint64_t versionNumber{2};

  EnergyDuDlambda VanDerWaals;
  EnergyDuDlambda VanDerWaalsTailCorrection;
  EnergyDuDlambda CoulombicReal;
  EnergyDuDlambda CoulombicFourier;
  EnergyDuDlambda totalInter;
  // Diagnostics only. The system polarization energy already contributes to the total.
  double directPolarization{};       // Energy share from a permanent source to a polarizable target.
  double directPolarizationTotal{};  // Sum over all sources, stored on the target diagonal.

  EnergyInter()
      : VanDerWaals(0.0, 0.0),
        VanDerWaalsTailCorrection(0.0, 0.0),
        CoulombicReal(0.0, 0.0),
        CoulombicFourier(0.0, 0.0),
        totalInter(0.0, 0.0)
  {
  }

  bool operator==(EnergyInter const&) const = default;

  void zero()
  {
    VanDerWaals = EnergyDuDlambda(0.0, 0.0);
    VanDerWaalsTailCorrection = EnergyDuDlambda(0.0, 0.0);
    CoulombicReal = EnergyDuDlambda(0.0, 0.0);
    CoulombicFourier = EnergyDuDlambda(0.0, 0.0);
    totalInter = EnergyDuDlambda(0.0, 0.0);
    directPolarization = 0.0;
    directPolarizationTotal = 0.0;
  }

  void sumTotal() { totalInter = VanDerWaals + VanDerWaalsTailCorrection + CoulombicReal + CoulombicFourier; }

  inline EnergyDuDlambda total() const
  {
    return VanDerWaals + VanDerWaalsTailCorrection + CoulombicReal + CoulombicFourier;
  }

  inline EnergyInter& operator+=(const EnergyInter& b)
  {
    this->VanDerWaals += b.VanDerWaals;
    this->VanDerWaalsTailCorrection += b.VanDerWaalsTailCorrection;
    this->CoulombicReal += b.CoulombicReal;
    this->CoulombicFourier += b.CoulombicFourier;
    this->totalInter += b.totalInter;
    this->directPolarization += b.directPolarization;
    this->directPolarizationTotal += b.directPolarizationTotal;
    return *this;
  }

  inline EnergyInter& operator-=(const EnergyInter& b)
  {
    this->VanDerWaals -= b.VanDerWaals;
    this->VanDerWaalsTailCorrection -= b.VanDerWaalsTailCorrection;
    this->CoulombicReal -= b.CoulombicReal;
    this->CoulombicFourier -= b.CoulombicFourier;
    this->totalInter -= b.totalInter;
    this->directPolarization -= b.directPolarization;
    this->directPolarizationTotal -= b.directPolarizationTotal;
    return *this;
  }

  inline EnergyInter operator-() const
  {
    EnergyInter v;
    v.VanDerWaals = -VanDerWaals;
    v.VanDerWaalsTailCorrection = -VanDerWaalsTailCorrection;
    v.CoulombicReal = -CoulombicReal;
    v.CoulombicFourier = -CoulombicFourier;
    v.totalInter = -totalInter;
    v.directPolarization = -directPolarization;
    v.directPolarizationTotal = -directPolarizationTotal;
    return v;
  }

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const EnergyInter& e);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, EnergyInter& e);
};

export inline EnergyInter operator+(const EnergyInter& a, const EnergyInter& b)
{
  EnergyInter m{};
  m.VanDerWaals = a.VanDerWaals + b.VanDerWaals;
  m.VanDerWaalsTailCorrection = a.VanDerWaalsTailCorrection + b.VanDerWaalsTailCorrection;
  m.CoulombicReal = a.CoulombicReal + b.CoulombicReal;
  m.CoulombicFourier = a.CoulombicFourier + b.CoulombicFourier;
  m.totalInter = a.totalInter + b.totalInter;
  m.directPolarization = a.directPolarization + b.directPolarization;
  m.directPolarizationTotal = a.directPolarizationTotal + b.directPolarizationTotal;
  return m;
}

export inline EnergyInter operator-(const EnergyInter& a, const EnergyInter& b)
{
  EnergyInter m{};
  m.VanDerWaals = a.VanDerWaals - b.VanDerWaals;
  m.VanDerWaalsTailCorrection = a.VanDerWaalsTailCorrection - b.VanDerWaalsTailCorrection;
  m.CoulombicReal = a.CoulombicReal - b.CoulombicReal;
  m.CoulombicFourier = a.CoulombicFourier - b.CoulombicFourier;
  m.totalInter = a.totalInter - b.totalInter;
  m.directPolarization = a.directPolarization - b.directPolarization;
  m.directPolarizationTotal = a.directPolarizationTotal - b.directPolarizationTotal;
  return m;
}

export inline EnergyInter operator*(const EnergyInter& a, const EnergyInter& b)
{
  EnergyInter m{};
  m.VanDerWaals = a.VanDerWaals * b.VanDerWaals;
  m.VanDerWaalsTailCorrection = a.VanDerWaalsTailCorrection * b.VanDerWaalsTailCorrection;
  m.CoulombicReal = a.CoulombicReal * b.CoulombicReal;
  m.CoulombicFourier = a.CoulombicFourier * b.CoulombicFourier;
  m.totalInter = a.totalInter * b.totalInter;
  m.directPolarization = a.directPolarization * b.directPolarization;
  m.directPolarizationTotal = a.directPolarizationTotal * b.directPolarizationTotal;
  return m;
}

export inline EnergyInter operator*(const double& a, const EnergyInter& b)
{
  EnergyInter m{};
  m.VanDerWaals = a * b.VanDerWaals;
  m.VanDerWaalsTailCorrection = a * b.VanDerWaalsTailCorrection;
  m.CoulombicReal = a * b.CoulombicReal;
  m.CoulombicFourier = a * b.CoulombicFourier;
  m.totalInter = a * b.totalInter;
  m.directPolarization = a * b.directPolarization;
  m.directPolarizationTotal = a * b.directPolarizationTotal;
  return m;
}

export inline EnergyInter operator/(const EnergyInter& a, const double& b)
{
  EnergyInter m{};
  m.VanDerWaals = a.VanDerWaals / b;
  m.VanDerWaalsTailCorrection = a.VanDerWaalsTailCorrection / b;
  m.CoulombicReal = a.CoulombicReal / b;
  m.CoulombicFourier = a.CoulombicFourier / b;
  m.totalInter = a.totalInter / b;
  m.directPolarization = a.directPolarization / b;
  m.directPolarizationTotal = a.directPolarizationTotal / b;
  return m;
}

export inline EnergyInter sqrt(const EnergyInter& a)
{
  EnergyInter m{};
  m.VanDerWaals = sqrt(a.VanDerWaals);
  m.VanDerWaalsTailCorrection = sqrt(a.VanDerWaalsTailCorrection);
  m.CoulombicReal = sqrt(a.CoulombicReal);
  m.CoulombicFourier = sqrt(a.CoulombicFourier);
  m.totalInter = sqrt(a.totalInter);
  m.directPolarization = std::sqrt(a.directPolarization);
  m.directPolarizationTotal = std::sqrt(a.directPolarizationTotal);
  return m;
}
