module;

module running_energy;

import std;

import units;
import archive;
import stringutils;
import json;

std::string RunningEnergy::printMC() const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;
  std::print(stream, "Total potential energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * potentialEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "    external field VDW{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field Real{}      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule VDW{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule Real{}  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule VDW{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule Real{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * tail, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald Fourier{}            {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_fourier, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald self{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_self, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald exclusion{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_exclusion, Units::displayedUnitOfEnergyString);

  if (std::fabs(bond) > 1e-10)
  {
    std::print(stream, "    intra bond{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bond, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(ureyBradley) > 1e-10)
  {
    std::print(stream, "    intra Urey-Bradley{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * ureyBradley, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bend) > 1e-10)
  {
    std::print(stream, "    intra bend{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bend, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(inversionBend) > 1e-10)
  {
    std::print(stream, "    intra inversion-bend{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * inversionBend, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(outOfPlaneBend) > 1e-10)
  {
    std::print(stream, "    out-of-plane bend{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * outOfPlaneBend, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(torsion) > 1e-10)
  {
    std::print(stream, "    intra torsion{}            {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * torsion, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(improperTorsion) > 1e-10)
  {
    std::print(stream, "    intra improper torsion{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * improperTorsion, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bondBond) > 1e-10)
  {
    std::print(stream, "    intra bond-bond{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bondBond, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bondBend) > 1e-10)
  {
    std::print(stream, "    intra bond-bend{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bondBend, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bondTorsion) > 1e-10)
  {
    std::print(stream, "    intra bond-torsion{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bondTorsion, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bendBend) > 1e-10)
  {
    std::print(stream, "    intra bend-bend{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bendBend, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(bendTorsion) > 1e-10)
  {
    std::print(stream, "    intra bend-torsion{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * bendTorsion, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(cmap) > 1e-10)
  {
    std::print(stream, "    intra CMAP{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * cmap, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(intraVDW) > 1e-10)
  {
    std::print(stream, "    intra VDW{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * intraVDW, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(intraCoul) > 1e-10)
  {
    std::print(stream, "    intra Coulombic{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * intraCoul, Units::displayedUnitOfEnergyString);
  }
  if (std::fabs(crossLink) > 1e-10)
  {
    std::print(stream, "    cross-link{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * crossLink, Units::displayedUnitOfEnergyString);
  }

  if (mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * mbxEnergy, Units::displayedUnitOfEnergyString);
  if (phastMBD != 0.0)
    std::print(stream, "    PHAST-MBD{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * phastMBD, Units::displayedUnitOfEnergyString);
  if (frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * frameworkInternal, Units::displayedUnitOfEnergyString);
  std::print(stream, "    polarization{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * polarization, Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda VDW{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaVDW(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Real{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaCharge(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Ewald{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaEwald(), Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

std::string RunningEnergy::printMCDiff(RunningEnergy &other) const
{
  std::ostringstream stream;
  RunningEnergy drift = *this - other;
  double conv = Units::EnergyToKelvin;

  std::print(stream, "\n");
  std::print(stream, "Energy statistics             |  Energy [{}]   | Recomputed [{}]|  Drift [{}]    |\n",
             Units::displayedUnitOfEnergyString, Units::displayedUnitOfEnergyString,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "========================================================================================================================\n");
  std::print(stream, "Total potential energy{}     | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * potentialEnergy(), conv * other.potentialEnergy(),
             conv * drift.potentialEnergy());
  std::print(stream, "    external field VDW{}     | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * externalFieldVDW, conv * other.externalFieldVDW,
             conv * drift.externalFieldVDW);
  std::print(stream, "    external field Real{}    | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * externalFieldCharge, conv * other.externalFieldCharge,
             conv * drift.externalFieldCharge);
  std::print(stream, "    framework-molecule VDW{} | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * frameworkMoleculeVDW,
             conv * other.frameworkMoleculeVDW, conv * drift.frameworkMoleculeVDW);
  std::print(stream, "    framework-molecule Real{}| {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * frameworkMoleculeCharge,
             conv * other.frameworkMoleculeCharge, conv * drift.frameworkMoleculeCharge);
  std::print(stream, "    molecule-molecule VDW{}  | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * moleculeMoleculeVDW, conv * other.moleculeMoleculeVDW,
             conv * drift.moleculeMoleculeVDW);
  std::print(stream, "    molecule-molecule Real{} | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * moleculeMoleculeCharge,
             conv * other.moleculeMoleculeCharge, conv * drift.moleculeMoleculeCharge);
  std::print(stream, "    Van der Waals (Tail){}   | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * tail, conv * other.tail, conv * drift.tail);
  std::print(stream, "    Ewald Fourier{}          | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * ewald_fourier, conv * other.ewald_fourier,
             conv * drift.ewald_fourier);
  std::print(stream, "    Ewald self{}             | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * ewald_self, conv * other.ewald_self,
             conv * drift.ewald_self);
  std::print(stream, "    Ewald exclusion{}        | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * ewald_exclusion, conv * other.ewald_exclusion,
             conv * drift.ewald_exclusion);
  std::print(stream, "    bond{}                   | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bond, conv * other.bond, conv * drift.bond);
  std::print(stream, "    Urey-Bradley{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * ureyBradley, conv * other.ureyBradley,
             conv * drift.ureyBradley);
  std::print(stream, "    bend{}                   | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bend, conv * other.bend, conv * drift.bend);
  std::print(stream, "    inversion bend{}         | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * inversionBend, conv * other.inversionBend,
             conv * drift.inversionBend);
  std::print(stream, "    out-of-plane bend{}      | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * outOfPlaneBend, conv * other.outOfPlaneBend,
             conv * drift.outOfPlaneBend);
  std::print(stream, "    torsion{}                | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * torsion, conv * other.torsion, conv * drift.torsion);
  std::print(stream, "    improper torsion{}       | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * improperTorsion, conv * other.improperTorsion,
             conv * drift.improperTorsion);
  std::print(stream, "    bond-bond{}              | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bondBond, conv * other.bondBond,
             conv * drift.bondBond);
  std::print(stream, "    bond-bend{}              | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bondBend, conv * other.bondBend,
             conv * drift.bondBend);
  std::print(stream, "    bond-torsion{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bondTorsion, conv * other.bondTorsion,
             conv * drift.bondTorsion);
  std::print(stream, "    bend-bend{}              | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bendBend, conv * other.bendBend,
             conv * drift.bendBend);
  std::print(stream, "    bend-torsion{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * bendTorsion, conv * other.bendTorsion,
             conv * drift.bendTorsion);
  std::print(stream, "    CMAP{}                   | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * cmap, conv * other.cmap, conv * drift.cmap);
  std::print(stream, "    intra VDW{}              | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * intraVDW, conv * other.intraVDW,
             conv * drift.intraVDW);
  std::print(stream, "    intra Coulombic{}        | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * intraCoul, conv * other.intraCoul,
             conv * drift.intraCoul);
  std::print(stream, "    cross-link{}             | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * crossLink, conv * other.crossLink,
             conv * drift.crossLink);
  if (frameworkInternal != 0.0 || other.frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}     | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
               Units::displayedUnitOfEnergyConversionString, conv * frameworkInternal, conv * other.frameworkInternal,
               conv * drift.frameworkInternal);
  if (mbxEnergy != 0.0 || other.mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                    | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
               Units::displayedUnitOfEnergyConversionString, conv * mbxEnergy, conv * other.mbxEnergy,
               conv * drift.mbxEnergy);
  if (phastMBD != 0.0 || other.phastMBD != 0.0)
    std::print(stream, "    PHAST-MBD{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
               Units::displayedUnitOfEnergyConversionString, conv * phastMBD, conv * other.phastMBD,
               conv * drift.phastMBD);
  std::print(stream, "    polarization{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * polarization, conv * other.polarization,
             conv * drift.polarization);
  std::print(stream, "    dU/dlambda VDW{}         | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * totalDudlambdaVDW(), conv * other.totalDudlambdaVDW(),
             conv * drift.totalDudlambdaVDW());
  std::print(stream, "    dU/dlambda Real{}        | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * totalDudlambdaCharge(), conv * other.totalDudlambdaCharge(),
             conv * drift.totalDudlambdaCharge());
  std::print(stream, "    dU/dlambda Ewald{}       | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * totalDudlambdaEwald(), conv * other.totalDudlambdaEwald(),
             conv * drift.totalDudlambdaEwald());
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");

  return stream.str();
}

// The potential-energy table of 'printMCDiff' followed by the kinetic, thermostat and thermobarostat rows and the
// conserved energy (declared but never defined before).
std::string RunningEnergy::printMDDiff(RunningEnergy& other) const
{
  std::ostringstream stream;
  RunningEnergy drift = *this - other;
  double conv = Units::EnergyToKelvin;

  std::print(stream, "{}", printMCDiff(other));
  std::print(stream, "Total kinetic energy{}       | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * kineticEnergy(), conv * other.kineticEnergy(),
             conv * drift.kineticEnergy());
  std::print(stream, "    translational{}          | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * translationalKineticEnergy,
             conv * other.translationalKineticEnergy, conv * drift.translationalKineticEnergy);
  std::print(stream, "    rotational{}             | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * rotationalKineticEnergy,
             conv * other.rotationalKineticEnergy, conv * drift.rotationalKineticEnergy);
  std::print(stream, "Baro/thermostat energy{}     | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * NoseHooverEnergy, conv * other.NoseHooverEnergy,
             conv * drift.NoseHooverEnergy);
  std::print(stream, "Thermobarostat enthalpy{}    | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * thermobarostatEnergy,
             conv * other.thermobarostatEnergy, conv * drift.thermobarostatEnergy);
  std::print(stream, "Conserved energy{}           | {: 10.6e} | {: 10.6e} | {: 10.6e} |\n",
             Units::displayedUnitOfEnergyConversionString, conv * conservedEnergy(), conv * other.conservedEnergy(),
             conv * drift.conservedEnergy());
  std::print(stream,
             "---------------------------------------------------------------------------------------------------------"
             "---------------\n");

  return stream.str();
}

std::string RunningEnergy::printMD() const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;
  std::print(stream, "Total potential energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * potentialEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field VDW{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field Real{}      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule VDW{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule Real{}  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule VDW{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule Real{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * tail, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald Fourier{}            {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_fourier, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald self{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_self, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald exclusion{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_exclusion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Urey-Bradley{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ureyBradley, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    inversion bend{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * inversionBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    out-of-plane bend{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * outOfPlaneBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    torsion{}                  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * torsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    improper torsion{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * improperTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bond{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bend{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-torsion{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-bend{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-torsion{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    CMAP{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * cmap, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra VDW{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra Coulombic{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraCoul, Units::displayedUnitOfEnergyString);
  std::print(stream, "    cross-link{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * crossLink, Units::displayedUnitOfEnergyString);
  if (mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * mbxEnergy, Units::displayedUnitOfEnergyString);
  if (frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * frameworkInternal, Units::displayedUnitOfEnergyString);
  std::print(stream, "    polarization{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * polarization, Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda VDW{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaVDW(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Real{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaCharge(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Ewald{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaEwald(), Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");
  std::print(stream, "Total kinetic energy{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * kineticEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    translational{}            {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * translationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    rotational{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * rotationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Baro/Thermostat energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * NoseHooverEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Thermobarostat enthalpy{}      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * thermobarostatEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Conserved energy{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * conservedEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

std::string RunningEnergy::printMC(const std::string &label) const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;
  std::print(stream, "Energy status {}\n", label);
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "Total potential energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * potentialEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field VDW{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field Real{}      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule VDW{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule Real{}  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule VDW{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule Real{}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * tail, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald Fourier{}            {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_fourier, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald self{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_self, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald exclusion{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_exclusion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Urey-Bradley{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ureyBradley, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    inversion bend{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * inversionBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    out-of-plane bend{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * outOfPlaneBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    torsion{}                  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * torsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    improper torsion{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * improperTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bond{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bend{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-torsion{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-bend{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-torsion{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    CMAP{}                     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * cmap, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra VDW{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra Coulombic{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraCoul, Units::displayedUnitOfEnergyString);
  std::print(stream, "    cross-link{}               {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * crossLink, Units::displayedUnitOfEnergyString);
  if (mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                      {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * mbxEnergy, Units::displayedUnitOfEnergyString);
  if (phastMBD != 0.0)
    std::print(stream, "    PHAST-MBD{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * phastMBD, Units::displayedUnitOfEnergyString);
  if (frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * frameworkInternal, Units::displayedUnitOfEnergyString);
  std::print(stream, "    polarization{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * polarization, Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda VDW{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaVDW(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Real{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaCharge(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Ewald{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaEwald(), Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

std::string RunningEnergy::printMD(const std::string &label, double referenceEnergy) const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;
  std::print(stream, "Energy status {}\n", label);
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "Conserved energy{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * conservedEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "Drift                          {: .6e} [-]\n\n",
             referenceEnergy != 0.0 ? std::abs((conservedEnergy() - referenceEnergy) / referenceEnergy) : 0.0);
  std::print(stream, "Total potential energy{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * potentialEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field VDW{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field Real{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule VDW{} {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule Real{}{: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule VDW{}  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule Real{} {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * tail, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald Fourier{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_fourier, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald self{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_self, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald exclusion{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_exclusion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Urey-Bradley{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ureyBradley, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    inversionBend{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * inversionBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    outOfPlaneBend{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * outOfPlaneBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    torsion{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * torsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    improper torsion{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * improperTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bond{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bend{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-torsion{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-bend{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-torsion{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    CMAP{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * cmap, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra VDW{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra Coulombic{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraCoul, Units::displayedUnitOfEnergyString);
  std::print(stream, "    cross-link{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * crossLink, Units::displayedUnitOfEnergyString);
  if (mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * mbxEnergy, Units::displayedUnitOfEnergyString);
  if (frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * frameworkInternal, Units::displayedUnitOfEnergyString);
  std::print(stream, "    polarization{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * polarization, Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda VDW{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaVDW(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Real{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaCharge(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Ewald{}       {: .6e} [{}]\n\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaEwald(), Units::displayedUnitOfEnergyString);
  std::print(stream, "Total kinetic energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * kineticEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    translation kinetic{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * translationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    rotational kinetic{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * rotationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Baro/thermostat energy{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * NoseHooverEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Thermobarostat enthalpy{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * thermobarostatEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

nlohmann::json RunningEnergy::jsonMC() const
{
  nlohmann::json status;

  double conv = Units::EnergyToKelvin;
  status["Total potential energy [K]"] = conv * potentialEnergy();
  status["external field VDW [K]"] = conv * externalFieldVDW;
  status["external field Real [K]"] = conv * externalFieldCharge;
  status["framework-molecule VDW [K]"] = conv * frameworkMoleculeVDW;
  status["framework-molecule Real [K]"] = conv * frameworkMoleculeCharge;
  status["molecule-molecule VDW [K]"] = conv * moleculeMoleculeVDW;
  status["molecule-molecule Real [K]"] = conv * moleculeMoleculeCharge;
  status["Van der Waals (Tail) [K]"] = conv * tail;
  status["Ewald Fourier [K]"] = conv * ewald_fourier;
  status["Ewald self [K]"] = conv * ewald_self;
  status["Ewald exclusion [K]"] = conv * ewald_exclusion;
  status["bond [K]"] = conv * bond;
  status["ureyBradley [K]"] = conv * ureyBradley;
  status["bend [K]"] = conv * bend;
  status["inversionBend [K]"] = conv * inversionBend;
  status["outOfPlaneBend [K]"] = conv * outOfPlaneBend;
  status["torsion [K]"] = conv * torsion;
  status["improperTorsion [K]"] = conv * improperTorsion;
  status["bondBond [K]"] = conv * bondBond;
  status["bondBend [K]"] = conv * bondBend;
  status["bondTorsion [K]"] = conv * bondTorsion;
  status["bendBend [K]"] = conv * bendBend;
  status["bendTorsion [K]"] = conv * bendTorsion;
  status["cmap [K]"] = conv * cmap;
  status["intra VDW [K]"] = conv * intraVDW;
  status["intra Coulombic [K]"] = conv * intraCoul;
  status["cross-link [K]"] = conv * crossLink;
  status["framework internal [K]"] = conv * frameworkInternal;
  status["MBX energy [K]"] = conv * mbxEnergy;
  status["PHAST-MBD correction [K]"] = conv * phastMBD;
  status["polarization [K]"] = conv * polarization;
  status["dU/dlambda VDW [K]"] = conv * totalDudlambdaVDW();
  status["dU/dlambda Real [K]"] = conv * totalDudlambdaCharge();
  status["dU/dlambda Ewald [K]"] = conv * totalDudlambdaEwald();

  return status;
}

nlohmann::json RunningEnergy::jsonMD() const
{
  nlohmann::json status = jsonMC();
  double conv = Units::EnergyToKelvin;
  status["Total kinetic energy [K]"] = conv * kineticEnergy();
  status["translational [K]"] = conv * translationalKineticEnergy;
  status["rotational [K]"] = conv * rotationalKineticEnergy;
  status["Baro/thermostat energy [K]"] = conv * NoseHooverEnergy;
  status["thermobarostat enthalpy [K]"] = conv * thermobarostatEnergy;
  status["Conserved energy [K]"] = conv * conservedEnergy();
  return status;
}

std::string RunningEnergy::repr() const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;
  std::print(stream, "Energy status\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "Conserved energy{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * conservedEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "Total potential energy{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * potentialEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field VDW{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    external field Real{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * externalFieldCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule VDW{} {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    framework-molecule Real{}{: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * frameworkMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule VDW{}  {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    molecule-molecule Real{} {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * moleculeMoleculeCharge, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * tail, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald Fourier{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_fourier, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald self{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_self, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Ewald exclusion{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ewald_exclusion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Urey-Bradley{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * ureyBradley, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    inversionBend{}          {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * inversionBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    outOfPlaneBend{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * outOfPlaneBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    torsion{}                {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * torsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    improper torsion{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * improperTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bond{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBond, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-bend{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bond-torsion{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bondTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-bend{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendBend, Units::displayedUnitOfEnergyString);
  std::print(stream, "    bend-torsion{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * bendTorsion, Units::displayedUnitOfEnergyString);
  std::print(stream, "    CMAP{}                   {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * cmap, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra VDW{}              {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraVDW, Units::displayedUnitOfEnergyString);
  std::print(stream, "    intra Coulombic{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * intraCoul, Units::displayedUnitOfEnergyString);
  std::print(stream, "    cross-link{}             {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * crossLink, Units::displayedUnitOfEnergyString);
  if (mbxEnergy != 0.0)
    std::print(stream, "    MBX{}                    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * mbxEnergy, Units::displayedUnitOfEnergyString);
  if (phastMBD != 0.0)
    std::print(stream, "    PHAST-MBD{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * phastMBD, Units::displayedUnitOfEnergyString);
  if (frameworkInternal != 0.0)
    std::print(stream, "    framework internal{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
               conv * frameworkInternal, Units::displayedUnitOfEnergyString);
  std::print(stream, "    polarization{}           {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * polarization, Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda VDW{}         {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaVDW(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Real{}        {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaCharge(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    dU/dlambda Ewald{}       {: .6e} [{}]\n\n", Units::displayedUnitOfEnergyConversionString,
             conv * totalDudlambdaEwald(), Units::displayedUnitOfEnergyString);
  std::print(stream, "Total kinetic energy{}       {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * kineticEnergy(), Units::displayedUnitOfEnergyString);
  std::print(stream, "    translation kinetic{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * translationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    rotational kinetic{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * rotationalKineticEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Baro/thermostat energy{}     {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * NoseHooverEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "Thermobarostat enthalpy{}    {: .6e} [{}]\n", Units::displayedUnitOfEnergyConversionString,
             conv * thermobarostatEnergy, Units::displayedUnitOfEnergyString);
  std::print(stream, "\n");

  return stream.str();
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const RunningEnergy &e)
{
  // Keep the previous layouts for runs without a separately evaluated host potential.
  const std::uint64_t version =
      e.phastMBD != 0.0 ? 4 : (e.frameworkInternal != 0.0 ? 3 : (e.mbxEnergy != 0.0 ? 2 : 1));
  archive << version;

  archive << e.externalFieldVDW;
  archive << e.frameworkMoleculeVDW;
  archive << e.moleculeMoleculeVDW;
  archive << e.externalFieldCharge;
  archive << e.frameworkMoleculeCharge;
  archive << e.moleculeMoleculeCharge;
  archive << e.ewald_fourier;
  archive << e.ewald_self;
  archive << e.ewald_exclusion;
  archive << e.bond;
  archive << e.ureyBradley;
  archive << e.bend;
  archive << e.inversionBend;
  archive << e.outOfPlaneBend;
  archive << e.torsion;
  archive << e.improperTorsion;
  archive << e.bondBond;
  archive << e.bondBend;
  archive << e.bondTorsion;
  archive << e.bendBend;
  archive << e.bendTorsion;
  archive << e.intraVDW;
  archive << e.intraCoul;
  archive << e.crossLink;
  archive << e.tail;
  archive << e.polarization;
  archive << e.dudlambdaVDW;
  archive << e.dudlambdaCharge;
  archive << e.dudlambdaEwald;
  archive << e.translationalKineticEnergy;
  archive << e.rotationalKineticEnergy;
  archive << e.NoseHooverEnergy;
  archive << e.thermobarostatEnergy;
  archive << e.cmap;
  if (version >= 2) archive << e.mbxEnergy;
  if (version >= 3) archive << e.frameworkInternal;
  if (version >= 4) archive << e.phastMBD;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, RunningEnergy &e)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > e.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'Component' at line {} in file {}\n", location.line(),
                                         location.file_name()));
  }

  e.hostGuest.reset();
  archive >> e.externalFieldVDW;
  archive >> e.frameworkMoleculeVDW;
  archive >> e.moleculeMoleculeVDW;
  archive >> e.externalFieldCharge;
  archive >> e.frameworkMoleculeCharge;
  archive >> e.moleculeMoleculeCharge;
  archive >> e.ewald_fourier;
  archive >> e.ewald_self;
  archive >> e.ewald_exclusion;
  archive >> e.bond;
  archive >> e.ureyBradley;
  archive >> e.bend;
  archive >> e.inversionBend;
  archive >> e.outOfPlaneBend;
  archive >> e.torsion;
  archive >> e.improperTorsion;
  archive >> e.bondBond;
  archive >> e.bondBend;
  archive >> e.bondTorsion;
  archive >> e.bendBend;
  archive >> e.bendTorsion;
  archive >> e.intraVDW;
  archive >> e.intraCoul;
  archive >> e.crossLink;
  archive >> e.tail;
  archive >> e.polarization;
  archive >> e.dudlambdaVDW;
  archive >> e.dudlambdaCharge;
  archive >> e.dudlambdaEwald;
  archive >> e.translationalKineticEnergy;
  archive >> e.rotationalKineticEnergy;
  archive >> e.NoseHooverEnergy;
  archive >> e.thermobarostatEnergy;
  archive >> e.cmap;
  e.mbxEnergy = 0.0;
  if (versionNumber >= 2) archive >> e.mbxEnergy;
  e.frameworkInternal = 0.0;
  if (versionNumber >= 3) archive >> e.frameworkInternal;
  e.phastMBD = 0.0;
  if (versionNumber >= 4) archive >> e.phastMBD;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("RunningEnergy: Error in binary restart\n"));
  }
#endif

  return archive;
}
