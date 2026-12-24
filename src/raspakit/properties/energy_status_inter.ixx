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
  double induction{};       // target row, permanent source column (host in the framework table)
  double inductionTotal{};  // all sources, on the target diagonal only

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
    induction = 0.0;
    inductionTotal = 0.0;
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
    this->induction += b.induction;
    this->inductionTotal += b.inductionTotal;
    return *this;
  }

  inline EnergyInter& operator-=(const EnergyInter& b)
  {
    this->VanDerWaals -= b.VanDerWaals;
    this->VanDerWaalsTailCorrection -= b.VanDerWaalsTailCorrection;
    this->CoulombicReal -= b.CoulombicReal;
    this->CoulombicFourier -= b.CoulombicFourier;
    this->totalInter -= b.totalInter;
    this->induction -= b.induction;
    this->inductionTotal -= b.inductionTotal;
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
    v.induction = -induction;
    v.inductionTotal = -inductionTotal;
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
  m.induction = a.induction + b.induction;
  m.inductionTotal = a.inductionTotal + b.inductionTotal;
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
  m.induction = a.induction - b.induction;
  m.inductionTotal = a.inductionTotal - b.inductionTotal;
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
  m.induction = a.induction * b.induction;
  m.inductionTotal = a.inductionTotal * b.inductionTotal;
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
  m.induction = a * b.induction;
  m.inductionTotal = a * b.inductionTotal;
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
  m.induction = a.induction / b;
  m.inductionTotal = a.inductionTotal / b;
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
  m.induction = std::sqrt(a.induction);
  m.inductionTotal = std::sqrt(a.inductionTotal);
  return m;
}
