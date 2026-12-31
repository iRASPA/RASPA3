module;

module system;

import std;

import randomnumbers;
import int3;
import uint3;
import double3;
import double3x3;
import atom;
import framework;
import forcefield;
import vdwparameters;
import simulationbox;
import units;
import interpolation_energy_grid;
import energy_bias_grid;
import interactions_framework_molecule;
import interactions_framework_molecule_grid;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_external_field_grid;

// The test statistics are ratios of sums that are zero for a neutral atom on the Coulomb grid, a dummy site without
// van der Waals interactions or no test points: no error rather than 0 / 0. And the Boltzmann weight of a strongly
// attractive point is bounded: exp(-beta U) overflowed past -beta U = 709.78.
static double gridTestRatio(double numerator, double denominator)
{
  return denominator > 0.0 ? numerator / denominator : 0.0;
}
static double gridTestBoltzmannWeight(double exponent) { return std::exp(std::min(exponent, 700.0)); }

// System interpolation grids: external-field and framework energy grid setup/validation.

void System::createExternalFieldInterpolationGrid(std::ostream& stream, std::size_t systemId)
{
  // use local random-number generator (so that it does not interfere with a binary-restart)
  RandomNumber random{std::nullopt};

  std::size_t numberOfGridTestPoints = forceField.settings.numberOfGridTestPoints;

  if(hasExternalField)
  {
    // A confining geometry (CylinderX/Y/Z, RectangleX/Y/Z) is a hard wall, not an energy surface: tabulated it
    // would be zero everywhere and, read first by the energy routines, switch the confinement off.
    const bool confiningGeometry =
        forceField.potentialEnergySurfaceType >= ForceField::PotentialEnergySurfaceType::CylinderX &&
        forceField.potentialEnergySurfaceType <= ForceField::PotentialEnergySurfaceType::RectangleZ;
    if (forceField.settings.useExternalFieldGrid && !confiningGeometry)
    {
      // a field read from file sets the grid dimensions, an analytic field is tabulated on the requested grid
      const bool fieldFromFile = forceField.potentialEnergySurfaceType == ForceField::PotentialEnergySurfaceType::GridFile;
      uint3 numberOfExternalFieldGridPoints = fieldFromFile ? InterpolationEnergyGrid::externalFieldGridDimensions(
                                                                  forceField.externalFieldGridFileName, simulationBox)
                                                            : forceField.settings.numberOfExternalFieldGridPoints;

      externalFieldInterpolationGrid = InterpolationEnergyGrid(simulationBox, forceField.potentialEnergySurfaceOrigin,
                                                      numberOfExternalFieldGridPoints, forceField.settings.interpolationScheme);

      std::print(stream, "Generating an external field interpolation grid ({}x{}x{})\n",
                 externalFieldInterpolationGrid->numberOfGridPoints.x, 
                 externalFieldInterpolationGrid->numberOfGridPoints.y, 
                 externalFieldInterpolationGrid->numberOfGridPoints.z);
      std::print(stream, "========================================================================================================================\n");
      externalFieldInterpolationGrid->makeExternalFieldInterpolationGrid(stream, forceField, simulationBox);

      // a field read from file has no analytic expression to test the grid against
      if (!fieldFromFile)
      {
        double count{};
        double summed_errors{};
        double boltzmann_weighted_difference_squared_summed{};
        double boltzmann_weighted_full_squared_summed{};

        for (std::size_t i = 0; i < numberOfGridTestPoints; ++i)
        {
          // generate random position in super cell
          double3 s = double3(random.uniform(), random.uniform(), random.uniform());
          double3 pos = simulationBox.cell * s;

          auto [interpolated_energy, interpolated_gradient, interpolated_hessian] =
              externalFieldInterpolationGrid->interpolateHessian(pos);

          // convert to Kelvin
          interpolated_energy *= Units::EnergyToKelvin;

          interpolated_gradient.x *= Units::EnergyToKelvin;
          interpolated_gradient.y *= Units::EnergyToKelvin;
          interpolated_gradient.z *= Units::EnergyToKelvin;

          interpolated_hessian.ax *= Units::EnergyToKelvin;
          interpolated_hessian.ay *= Units::EnergyToKelvin;
          interpolated_hessian.az *= Units::EnergyToKelvin;
          interpolated_hessian.bx *= Units::EnergyToKelvin;
          interpolated_hessian.by *= Units::EnergyToKelvin;
          interpolated_hessian.bz *= Units::EnergyToKelvin;
          interpolated_hessian.cx *= Units::EnergyToKelvin;
          interpolated_hessian.cy *= Units::EnergyToKelvin;
          interpolated_hessian.cz *= Units::EnergyToKelvin;

          double analytical_energy{};
          double3 analytical_gradient{};
          double3x3 analytical_hessian{};
          switch (forceField.settings.interpolationScheme)
          {
            case ForceFieldSettings::InterpolationScheme::Polynomial:
            {
              std::array<double, 8> analytical_polynomial = Interactions::calculateTricubicFractionalAtPositionExternalField(
                   forceField, simulationBox, pos + forceField.potentialEnergySurfaceOrigin);

              analytical_energy = analytical_polynomial[0] * Units::EnergyToKelvin;
            }
            break;
            case ForceFieldSettings::InterpolationScheme::Tricubic:
            {
              std::array<double, 8> analytical_tricubic = Interactions::calculateTricubicFractionalAtPositionExternalField(
                   forceField, simulationBox, pos + forceField.potentialEnergySurfaceOrigin);

              analytical_energy = analytical_tricubic[0] * Units::EnergyToKelvin;

              // convert gradient from fractional to Cartesian
              analytical_gradient =
                  simulationBox.inverseCell.transpose() *
                  double3(analytical_tricubic[1], analytical_tricubic[2], analytical_tricubic[3]);

              analytical_gradient.x *= Units::EnergyToKelvin;
              analytical_gradient.y *= Units::EnergyToKelvin;
              analytical_gradient.z *= Units::EnergyToKelvin;
            }
            break;
            case ForceFieldSettings::InterpolationScheme::Triquintic:
            {
              std::array<double, 27> analytical_triquintic = Interactions::calculateTriquinticFractionalAtPositionExternalField(
                   forceField, simulationBox, pos + forceField.potentialEnergySurfaceOrigin);

              analytical_energy = analytical_triquintic[0] * Units::EnergyToKelvin;

              // convert gradient from fractional to Cartesian
              analytical_gradient =
                  simulationBox.inverseCell.transpose() *
                  double3(analytical_triquintic[1], analytical_triquintic[2], analytical_triquintic[3]);

              analytical_gradient.x *= Units::EnergyToKelvin;
              analytical_gradient.y *= Units::EnergyToKelvin;
              analytical_gradient.z *= Units::EnergyToKelvin;

              double3x3 hessian =
                  double3x3(analytical_triquintic[4], analytical_triquintic[5], analytical_triquintic[6],
                            analytical_triquintic[5], analytical_triquintic[7], analytical_triquintic[8],
                            analytical_triquintic[6], analytical_triquintic[8], analytical_triquintic[9]);
              analytical_hessian =
                  simulationBox.inverseCell.transpose() * hessian * simulationBox.inverseCell;

              analytical_hessian.ax *= Units::EnergyToKelvin;
              analytical_hessian.ay *= Units::EnergyToKelvin;
              analytical_hessian.az *= Units::EnergyToKelvin;
              analytical_hessian.bx *= Units::EnergyToKelvin;
              analytical_hessian.by *= Units::EnergyToKelvin;
              analytical_hessian.bz *= Units::EnergyToKelvin;
              analytical_hessian.cx *= Units::EnergyToKelvin;
              analytical_hessian.cy *= Units::EnergyToKelvin;
              analytical_hessian.cz *= Units::EnergyToKelvin;
            }
            break;
          }

          double boltzmann_weight_value = gridTestBoltzmannWeight(-beta * analytical_energy * Units::KelvinToEnergy);
          double difference = analytical_energy - interpolated_energy;

          summed_errors += std::fabs(difference);
          count += 1.0;

          boltzmann_weighted_difference_squared_summed += difference * difference * boltzmann_weight_value;
          boltzmann_weighted_full_squared_summed += boltzmann_weight_value;
        }

        std::print(stream, "Testing external-field interpolation grid ({}x{}x{})\n", numberOfExternalFieldGridPoints.x,
                   numberOfExternalFieldGridPoints.y, numberOfExternalFieldGridPoints.z);
        std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
        std::print(stream, "(Using {} points for testing)\n\n", numberOfGridTestPoints);

        std::print(stream, "Absolute error energy:                  {}\n\n", gridTestRatio(summed_errors, count));
        std::print(stream, "Boltzmann weighted error energy:        {}\n\n",
                          std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed, boltzmann_weighted_full_squared_summed)));
      }
    }
  }

  if (forceField.settings.writeExternalFieldInterpolationGrid && externalFieldInterpolationGrid.has_value())
  {
    externalFieldInterpolationGrid->writeOutput(systemId, simulationBox, forceField);
  }
}

void System::createFrameworkInterpolationGrids(std::ostream& stream)
{
  // use local random-number generator (so that it does not interfere with a binary-restart)
  RandomNumber random{std::nullopt};

  std::size_t numberOfGridTestPoints = forceField.settings.numberOfGridTestPoints;

  if (framework.has_value())
  {
    // With polarization the framework-molecule interaction is evaluated pairwise everywhere (the electric field
    // at the molecule atoms needs the framework atoms). The CBMC growth must then see the same pairwise
    // interaction, otherwise its running energies carry the grid interpolation error against the recomputed total.
    if (forceField.computePolarization && !forceField.settings.gridPseudoAtomIndices.empty())
    {
      std::print(stream,
                 "Framework interpolation grids are not used with 'ComputePolarization': the framework-molecule\n"
                 "interaction is evaluated pairwise together with the electric field.\n\n");
      createEnergyBiasGrids(stream);
      return;
    }

    // The Coulomb grid tabulates the real-space Ewald term, and with charges on an atom reads its Van der Waals and
    // its Coulomb grid together (Interactions::computeFrameworkMoleculeEnergy, CBMC): under another charge method no
    // grid is read at all, and the grids, the Ewald one among them, were built (and tested) for nothing.
    if (forceField.useCharge && forceField.chargeMethod != ForceField::ChargeMethod::Ewald &&
        !forceField.settings.gridPseudoAtomIndices.empty())
    {
      std::print(stream,
                 "Framework interpolation grids are not used with the charge method '{}': the grids hold the real-space\n"
                 "Ewald term, and the framework-molecule interaction is evaluated pairwise.\n\n",
                 ForceField::chargeMethodName(forceField.chargeMethod));
      createEnergyBiasGrids(stream);
      return;
    }

    uint3 numberOfCoulombGridPoints{};
    if (forceField.settings.numberOfCoulombGridPoints.has_value())
    {
      numberOfCoulombGridPoints = forceField.settings.numberOfCoulombGridPoints.value();
    }
    else
    {
      const double3 perpendicular_widths = framework->simulationBox.perpendicularWidths();
      numberOfCoulombGridPoints.x =
          static_cast<std::size_t>(perpendicular_widths.x / forceField.settings.spacingCoulombGrid + 0.5);
      numberOfCoulombGridPoints.y =
          static_cast<std::size_t>(perpendicular_widths.y / forceField.settings.spacingCoulombGrid + 0.5);
      numberOfCoulombGridPoints.z =
          static_cast<std::size_t>(perpendicular_widths.z / forceField.settings.spacingCoulombGrid + 0.5);
    }

    // also create a Charge grid when needed (not when the simulation carries no charges at all)
    if (!forceField.settings.gridPseudoAtomIndices.empty() && forceField.useCharge)
    {
      std::print(stream, "Generating an Ewald Real interpolation grid ({}x{}x{}) for a unit charge\n",
                 numberOfCoulombGridPoints.x, numberOfCoulombGridPoints.y, numberOfCoulombGridPoints.z);
      std::print(stream, "========================================================================================================================\n");

      interpolationGrids.back() =
          InterpolationEnergyGrid(framework->simulationBox, forceField.potentialEnergySurfaceOrigin,
                                  numberOfCoulombGridPoints, forceField.settings.interpolationScheme);
      interpolationGrids.back()->makeFrameworkInterpolationGrid(stream, ForceFieldSettings::InterpolationGridType::EwaldReal, forceField,
                                                       framework.value(), forceField.cutOffCoulomb, 0);
    }

    uint3 numberOfVDWGridPoints{};
    if (forceField.settings.numberOfVDWGridPoints.has_value())
    {
      numberOfVDWGridPoints = forceField.settings.numberOfVDWGridPoints.value();
    }
    else
    {
      const double3 perpendicular_widths = framework->simulationBox.perpendicularWidths();
      numberOfVDWGridPoints.x = static_cast<std::size_t>(perpendicular_widths.x / forceField.settings.spacingVDWGrid + 0.5);
      numberOfVDWGridPoints.y = static_cast<std::size_t>(perpendicular_widths.y / forceField.settings.spacingVDWGrid + 0.5);
      numberOfVDWGridPoints.z = static_cast<std::size_t>(perpendicular_widths.z / forceField.settings.spacingVDWGrid + 0.5);
    }

    // The VDW grid tabulates the 12-6 Lennard-Jones form of every framework-guest pair (and nothing for a pair
    // without interaction): a pair of any other form (Buckingham, Mie, Feynman-Hibbs, the switched and
    // shifted-force forms, ...) would be interpolated as a Lennard-Jones potential it is not.
    for (const std::size_t& index : forceField.settings.gridPseudoAtomIndices)
    {
      for (const Atom& atom : framework->unitCellAtoms)
      {
        const VDWParameters::Type type = forceField(index, static_cast<std::size_t>(atom.type)).type;
        if (type != VDWParameters::Type::LennardJones && type != VDWParameters::Type::None)
        {
          throw std::runtime_error(std::format(
              "[Interpolation grids]: the framework-{} interaction of '{}' is of the form '{}', and the VDW "
              "interpolation grid only tabulates Lennard-Jones; switch off 'UseInterpolationGrids' for it\n",
              forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].name, forceField.pseudoAtoms[index].name,
              VDWParameters::nameOfType(type)));
        }
      }
    }

    for (const std::size_t& index : forceField.settings.gridPseudoAtomIndices)
    {
      std::print(stream, "Generating an VDW interpolation grid ({}x{}x{}) for {}\n", numberOfVDWGridPoints.x,
                 numberOfVDWGridPoints.y, numberOfVDWGridPoints.z, forceField.pseudoAtoms[index].name);
      std::print(stream, "========================================================================================================================\n");

      interpolationGrids[index] =
          InterpolationEnergyGrid(framework->simulationBox, forceField.potentialEnergySurfaceOrigin, numberOfVDWGridPoints, forceField.settings.interpolationScheme);
      interpolationGrids[index]->makeFrameworkInterpolationGrid(stream, ForceFieldSettings::InterpolationGridType::LennardJones,
                                                       forceField, framework.value(), forceField.cutOffFrameworkVDW,
                                                       index);

      double boltzmann_weight_summed_vdw{};
      double boltzmann_weighted_energy_full_summed_vdw{};
      double boltzmann_weighted_energy_interpolated_summed_vdw{};
      double boltzmann_weighted_difference_squared_summed_vdw{};
      double boltzmann_weighted_full_squared_summed_vdw{};

      double3 boltzmann_weighted_gradient_full_summed_vdw{};
      double3 boltzmann_weighted_gradient_interpolated_summed_vdw{};
      double3 boltzmann_weighted_difference_squared_summed_vdw_gradient{};
      double3 boltzmann_weighted_full_squared_summed_vdw_gradient{};

      double3x3 boltzmann_weighted_hessian_full_summed_vdw{};
      double3x3 boltzmann_weighted_hessian_interpolated_summed_vdw{};
      double3x3 boltzmann_weighted_difference_squared_summed_vdw_hessian{};
      double3x3 boltzmann_weighted_full_squared_summed_vdw_hessian{};

      double boltzmann_weight_summed_real_ewald{};
      double boltzmann_weighted_energy_full_summed_real_ewald{};
      double boltzmann_weighted_energy_interpolated_summed_real_ewald{};
      double boltzmann_weighted_difference_squared_summed_real_ewald{};
      double boltzmann_weighted_full_squared_summed_real_ewald{};

      double3 boltzmann_weighted_gradient_full_summed_real_ewald{};
      double3 boltzmann_weighted_gradient_interpolated_summed_real_ewald{};
      double3 boltzmann_weighted_difference_squared_summed_real_ewald_gradient{};
      double3 boltzmann_weighted_full_squared_summed_real_ewald_gradient{};

      double3x3 boltzmann_weighted_hessian_full_summed_real_ewald{};
      double3x3 boltzmann_weighted_hessian_interpolated_summed_real_ewald{};
      double3x3 boltzmann_weighted_difference_squared_summed_real_ewald_hessian{};
      double3x3 boltzmann_weighted_full_squared_summed_real_ewald_hessian{};

      for (std::size_t i = 0; i < numberOfGridTestPoints; ++i)
      {
        // generate random position in super cell
        double3 s = double3(random.uniform(), random.uniform(), random.uniform());
        double3 pos = simulationBox.cell * s;

        auto [interpolated_energy_vdw, interpolated_gradient_vdw, interpolated_hessian_vdw] =
            interpolationGrids[index]->interpolateHessian(pos);

        // convert to Kelvin
        interpolated_energy_vdw *= Units::EnergyToKelvin;
        interpolated_gradient_vdw.x *= Units::EnergyToKelvin;
        interpolated_gradient_vdw.y *= Units::EnergyToKelvin;
        interpolated_gradient_vdw.z *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.ax *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.ay *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.az *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.bx *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.by *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.bz *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.cx *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.cy *= Units::EnergyToKelvin;
        interpolated_hessian_vdw.cz *= Units::EnergyToKelvin;

        double analytical_vdw_energy{};
        double3 analytical_vdw_gradient{};
        double3x3 analytical_vdw_hessian{};
        switch (forceField.settings.interpolationScheme)
        {
          case ForceFieldSettings::InterpolationScheme::Polynomial:
          {
            double analytical_vdw_quintic =
                Interactions::calculateEnergyAtPosition(ForceFieldSettings::InterpolationGridType::LennardJones, forceField,
                                                        simulationBox, pos, index, spanOfFrameworkAtoms());

            analytical_vdw_energy = analytical_vdw_quintic * Units::EnergyToKelvin;
          }
          break;
          case ForceFieldSettings::InterpolationScheme::Tricubic:
          {
            std::array<double, 8> analytical_vdw_tricubic = Interactions::calculateTricubicFractionalAtPosition(
                ForceFieldSettings::InterpolationGridType::LennardJones, forceField, simulationBox, pos, index,
                framework->simulationBox, spanOfFrameworkAtoms());

            analytical_vdw_energy = analytical_vdw_tricubic[0] * Units::EnergyToKelvin;

            // convert gradient from fractional to Cartesian
            analytical_vdw_gradient =
                framework->simulationBox.inverseCell.transpose() *
                double3(analytical_vdw_tricubic[1], analytical_vdw_tricubic[2], analytical_vdw_tricubic[3]);

            analytical_vdw_gradient.x *= Units::EnergyToKelvin;
            analytical_vdw_gradient.y *= Units::EnergyToKelvin;
            analytical_vdw_gradient.z *= Units::EnergyToKelvin;
          }
          break;
          case ForceFieldSettings::InterpolationScheme::Triquintic:
          {
            std::array<double, 27> analytical_vdw_triquintic = Interactions::calculateTriquinticFractionalAtPosition(
                ForceFieldSettings::InterpolationGridType::LennardJones, forceField, simulationBox, pos, index,
                framework->simulationBox, spanOfFrameworkAtoms());

            analytical_vdw_energy = analytical_vdw_triquintic[0] * Units::EnergyToKelvin;

            // convert gradient from fractional to Cartesian
            analytical_vdw_gradient =
                framework->simulationBox.inverseCell.transpose() *
                double3(analytical_vdw_triquintic[1], analytical_vdw_triquintic[2], analytical_vdw_triquintic[3]);

            analytical_vdw_gradient.x *= Units::EnergyToKelvin;
            analytical_vdw_gradient.y *= Units::EnergyToKelvin;
            analytical_vdw_gradient.z *= Units::EnergyToKelvin;

            double3x3 hessian =
                double3x3(analytical_vdw_triquintic[4], analytical_vdw_triquintic[5], analytical_vdw_triquintic[6],
                          analytical_vdw_triquintic[5], analytical_vdw_triquintic[7], analytical_vdw_triquintic[8],
                          analytical_vdw_triquintic[6], analytical_vdw_triquintic[8], analytical_vdw_triquintic[9]);
            analytical_vdw_hessian =
                framework->simulationBox.inverseCell.transpose() * hessian * framework->simulationBox.inverseCell;

            analytical_vdw_hessian.ax *= Units::EnergyToKelvin;
            analytical_vdw_hessian.ay *= Units::EnergyToKelvin;
            analytical_vdw_hessian.az *= Units::EnergyToKelvin;
            analytical_vdw_hessian.bx *= Units::EnergyToKelvin;
            analytical_vdw_hessian.by *= Units::EnergyToKelvin;
            analytical_vdw_hessian.bz *= Units::EnergyToKelvin;
            analytical_vdw_hessian.cx *= Units::EnergyToKelvin;
            analytical_vdw_hessian.cy *= Units::EnergyToKelvin;
            analytical_vdw_hessian.cz *= Units::EnergyToKelvin;
          }
          break;
        }

        double boltzmann_weight_vdw = gridTestBoltzmannWeight(-beta * analytical_vdw_energy * Units::KelvinToEnergy);

        boltzmann_weight_summed_vdw += boltzmann_weight_vdw;

        boltzmann_weighted_energy_interpolated_summed_vdw += interpolated_energy_vdw * boltzmann_weight_vdw;
        boltzmann_weighted_energy_full_summed_vdw += analytical_vdw_energy * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw += (analytical_vdw_energy - interpolated_energy_vdw) *
                                                            (analytical_vdw_energy - interpolated_energy_vdw) *
                                                            boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw +=
            analytical_vdw_energy * analytical_vdw_energy * boltzmann_weight_vdw;

        // gradient
        boltzmann_weighted_gradient_interpolated_summed_vdw.x += interpolated_gradient_vdw.x * boltzmann_weight_vdw;
        boltzmann_weighted_gradient_interpolated_summed_vdw.y += interpolated_gradient_vdw.y * boltzmann_weight_vdw;
        boltzmann_weighted_gradient_interpolated_summed_vdw.z += interpolated_gradient_vdw.z * boltzmann_weight_vdw;

        boltzmann_weighted_gradient_full_summed_vdw.x += analytical_vdw_gradient.x * boltzmann_weight_vdw;
        boltzmann_weighted_gradient_full_summed_vdw.y += analytical_vdw_gradient.y * boltzmann_weight_vdw;
        boltzmann_weighted_gradient_full_summed_vdw.z += analytical_vdw_gradient.z * boltzmann_weight_vdw;

        boltzmann_weighted_difference_squared_summed_vdw_gradient.x +=
            (analytical_vdw_gradient.x - interpolated_gradient_vdw.x) *
            (analytical_vdw_gradient.x - interpolated_gradient_vdw.x) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_gradient.y +=
            (analytical_vdw_gradient.y - interpolated_gradient_vdw.y) *
            (analytical_vdw_gradient.y - interpolated_gradient_vdw.y) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_gradient.z +=
            (analytical_vdw_gradient.z - interpolated_gradient_vdw.z) *
            (analytical_vdw_gradient.z - interpolated_gradient_vdw.z) * boltzmann_weight_vdw;

        boltzmann_weighted_full_squared_summed_vdw_gradient.x +=
            analytical_vdw_gradient.x * analytical_vdw_gradient.x * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_gradient.y +=
            analytical_vdw_gradient.y * analytical_vdw_gradient.y * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_gradient.z +=
            analytical_vdw_gradient.z * analytical_vdw_gradient.z * boltzmann_weight_vdw;

        // Hessian
        boltzmann_weighted_hessian_interpolated_summed_vdw.ax += interpolated_hessian_vdw.ax * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_interpolated_summed_vdw.ay += interpolated_hessian_vdw.ay * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_interpolated_summed_vdw.az += interpolated_hessian_vdw.az * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_interpolated_summed_vdw.by += interpolated_hessian_vdw.by * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_interpolated_summed_vdw.bz += interpolated_hessian_vdw.bz * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_interpolated_summed_vdw.cz += interpolated_hessian_vdw.cz * boltzmann_weight_vdw;

        boltzmann_weighted_hessian_full_summed_vdw.ax += analytical_vdw_hessian.ax * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_full_summed_vdw.ay += analytical_vdw_hessian.ay * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_full_summed_vdw.az += analytical_vdw_hessian.az * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_full_summed_vdw.by += analytical_vdw_hessian.by * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_full_summed_vdw.bz += analytical_vdw_hessian.bz * boltzmann_weight_vdw;
        boltzmann_weighted_hessian_full_summed_vdw.cz += analytical_vdw_hessian.cz * boltzmann_weight_vdw;

        boltzmann_weighted_difference_squared_summed_vdw_hessian.ax +=
            (analytical_vdw_hessian.ax - interpolated_hessian_vdw.ax) *
            (analytical_vdw_hessian.ax - interpolated_hessian_vdw.ax) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_hessian.ay +=
            (analytical_vdw_hessian.ay - interpolated_hessian_vdw.ay) *
            (analytical_vdw_hessian.ay - interpolated_hessian_vdw.ay) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_hessian.az +=
            (analytical_vdw_hessian.az - interpolated_hessian_vdw.az) *
            (analytical_vdw_hessian.az - interpolated_hessian_vdw.az) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_hessian.by +=
            (analytical_vdw_hessian.by - interpolated_hessian_vdw.by) *
            (analytical_vdw_hessian.by - interpolated_hessian_vdw.by) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_hessian.bz +=
            (analytical_vdw_hessian.bz - interpolated_hessian_vdw.bz) *
            (analytical_vdw_hessian.bz - interpolated_hessian_vdw.bz) * boltzmann_weight_vdw;
        boltzmann_weighted_difference_squared_summed_vdw_hessian.cz +=
            (analytical_vdw_hessian.cz - interpolated_hessian_vdw.cz) *
            (analytical_vdw_hessian.cz - interpolated_hessian_vdw.cz) * boltzmann_weight_vdw;

        boltzmann_weighted_full_squared_summed_vdw_hessian.ax +=
            analytical_vdw_hessian.ax * analytical_vdw_hessian.ax * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_hessian.ay +=
            analytical_vdw_hessian.ay * analytical_vdw_hessian.ay * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_hessian.az +=
            analytical_vdw_hessian.az * analytical_vdw_hessian.az * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_hessian.by +=
            analytical_vdw_hessian.by * analytical_vdw_hessian.by * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_hessian.bz +=
            analytical_vdw_hessian.bz * analytical_vdw_hessian.bz * boltzmann_weight_vdw;
        boltzmann_weighted_full_squared_summed_vdw_hessian.cz +=
            analytical_vdw_hessian.cz * analytical_vdw_hessian.cz * boltzmann_weight_vdw;

        // test charges when no VDW overlap detected (putting a unit charge on top of negative framework atom can lead
        // to very negative energies)
        if (forceField.useCharge && analytical_vdw_energy * Units::KelvinToEnergy < forceField.energyOverlapCriteria)
        {
          double charge = forceField.pseudoAtoms[index].charge;
          auto [interpolated_value_real_ewald, interpolated_gradient_real_ewald, interpolated_hessian_real_ewald] =
              interpolationGrids.back()->interpolateHessian(pos);

          interpolated_value_real_ewald *= (charge * Units::EnergyToKelvin);
          interpolated_gradient_real_ewald.x *= (charge * Units::EnergyToKelvin);
          interpolated_gradient_real_ewald.y *= (charge * Units::EnergyToKelvin);
          interpolated_gradient_real_ewald.z *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.ax *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.ay *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.az *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.bx *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.by *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.bz *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.cx *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.cy *= (charge * Units::EnergyToKelvin);
          interpolated_hessian_real_ewald.cz *= (charge * Units::EnergyToKelvin);

          double analytical_real_ewald_energy{};
          double3 analytical_real_ewald_gradient{};
          double3x3 analytical_real_ewald_hessian{};
          switch (forceField.settings.interpolationScheme)
          {
            case ForceFieldSettings::InterpolationScheme::Polynomial:
            {
              double analytical_real_ewald_tricubic =
                  Interactions::calculateEnergyAtPosition(ForceFieldSettings::InterpolationGridType::EwaldReal, forceField,
                                                          simulationBox, pos, index, spanOfFrameworkAtoms());

              analytical_real_ewald_energy = charge * analytical_real_ewald_tricubic * Units::EnergyToKelvin;
            }
            break;
            case ForceFieldSettings::InterpolationScheme::Tricubic:
            {
              std::array<double, 8> analytical_real_ewald_tricubic =
                  Interactions::calculateTricubicFractionalAtPosition(ForceFieldSettings::InterpolationGridType::EwaldReal,
                                                                      forceField, simulationBox, pos, index,
                                                                      framework->simulationBox, spanOfFrameworkAtoms());

              analytical_real_ewald_energy = charge * analytical_real_ewald_tricubic[0] * Units::EnergyToKelvin;

              // convert gradient from fractional to Cartesian
              analytical_real_ewald_gradient =
                  framework->simulationBox.inverseCell.transpose() * double3(analytical_real_ewald_tricubic[1],
                                                                             analytical_real_ewald_tricubic[2],
                                                                             analytical_real_ewald_tricubic[3]);
              analytical_real_ewald_gradient.x *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_gradient.y *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_gradient.z *= (charge * Units::EnergyToKelvin);
            }
            break;
            case ForceFieldSettings::InterpolationScheme::Triquintic:
            {
              std::array<double, 27> analytical_real_ewald_triquintic =
                  Interactions::calculateTriquinticFractionalAtPosition(
                      ForceFieldSettings::InterpolationGridType::EwaldReal, forceField, simulationBox, pos, index,
                      framework->simulationBox, spanOfFrameworkAtoms());

              analytical_real_ewald_energy = charge * analytical_real_ewald_triquintic[0] * Units::EnergyToKelvin;

              // convert gradient from fractional to Cartesian
              analytical_real_ewald_gradient =
                  framework->simulationBox.inverseCell.transpose() * double3(analytical_real_ewald_triquintic[1],
                                                                             analytical_real_ewald_triquintic[2],
                                                                             analytical_real_ewald_triquintic[3]);

              analytical_real_ewald_gradient.x *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_gradient.y *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_gradient.z *= (charge * Units::EnergyToKelvin);

              double3x3 hessian = double3x3(analytical_real_ewald_triquintic[4], analytical_real_ewald_triquintic[5],
                                            analytical_real_ewald_triquintic[6], analytical_real_ewald_triquintic[5],
                                            analytical_real_ewald_triquintic[7], analytical_real_ewald_triquintic[8],
                                            analytical_real_ewald_triquintic[6], analytical_real_ewald_triquintic[8],
                                            analytical_real_ewald_triquintic[9]);
              analytical_real_ewald_hessian =
                  framework->simulationBox.inverseCell.transpose() * hessian * framework->simulationBox.inverseCell;

              analytical_real_ewald_hessian.ax *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.ay *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.az *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.bx *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.by *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.bz *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.cx *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.cy *= (charge * Units::EnergyToKelvin);
              analytical_real_ewald_hessian.cz *= (charge * Units::EnergyToKelvin);
            }
            break;
          }

          double boltzmann_weight_real_ewald = gridTestBoltzmannWeight(-beta * analytical_vdw_energy * Units::KelvinToEnergy);

          boltzmann_weight_summed_real_ewald += boltzmann_weight_real_ewald;

          // energy
          boltzmann_weighted_energy_interpolated_summed_real_ewald +=
              interpolated_value_real_ewald * boltzmann_weight_real_ewald;
          boltzmann_weighted_energy_full_summed_real_ewald +=
              analytical_real_ewald_energy * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald +=
              (analytical_real_ewald_energy - interpolated_value_real_ewald) *
              (analytical_real_ewald_energy - interpolated_value_real_ewald) * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald +=
              analytical_real_ewald_energy * analytical_real_ewald_energy * boltzmann_weight_real_ewald;

          // gradients
          boltzmann_weighted_gradient_interpolated_summed_real_ewald.x +=
              interpolated_gradient_real_ewald.x * boltzmann_weight_real_ewald;
          boltzmann_weighted_gradient_interpolated_summed_real_ewald.y +=
              interpolated_gradient_real_ewald.y * boltzmann_weight_real_ewald;
          boltzmann_weighted_gradient_interpolated_summed_real_ewald.z +=
              interpolated_gradient_real_ewald.z * boltzmann_weight_real_ewald;

          boltzmann_weighted_gradient_full_summed_real_ewald.x +=
              analytical_real_ewald_gradient.x * boltzmann_weight_real_ewald;
          boltzmann_weighted_gradient_full_summed_real_ewald.y +=
              analytical_real_ewald_gradient.y * boltzmann_weight_real_ewald;
          boltzmann_weighted_gradient_full_summed_real_ewald.z +=
              analytical_real_ewald_gradient.z * boltzmann_weight_real_ewald;

          boltzmann_weighted_difference_squared_summed_real_ewald_gradient.x +=
              (analytical_real_ewald_gradient.x - interpolated_gradient_real_ewald.x) *
              (analytical_real_ewald_gradient.x - interpolated_gradient_real_ewald.x) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_gradient.y +=
              (analytical_real_ewald_gradient.y - interpolated_gradient_real_ewald.y) *
              (analytical_real_ewald_gradient.y - interpolated_gradient_real_ewald.y) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_gradient.z +=
              (analytical_real_ewald_gradient.z - interpolated_gradient_real_ewald.z) *
              (analytical_real_ewald_gradient.z - interpolated_gradient_real_ewald.z) * boltzmann_weight_real_ewald;

          boltzmann_weighted_full_squared_summed_real_ewald_gradient.x +=
              analytical_real_ewald_gradient.x * analytical_real_ewald_gradient.x * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_gradient.y +=
              analytical_real_ewald_gradient.y * analytical_real_ewald_gradient.y * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_gradient.z +=
              analytical_real_ewald_gradient.z * analytical_real_ewald_gradient.z * boltzmann_weight_real_ewald;

          // Hessian
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.ax +=
              interpolated_hessian_real_ewald.ax * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.ay +=
              interpolated_hessian_real_ewald.ay * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.az +=
              interpolated_hessian_real_ewald.az * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.by +=
              interpolated_hessian_real_ewald.by * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.bz +=
              interpolated_hessian_real_ewald.bz * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_interpolated_summed_real_ewald.cz +=
              interpolated_hessian_real_ewald.cz * boltzmann_weight_real_ewald;

          boltzmann_weighted_hessian_full_summed_real_ewald.ax +=
              analytical_real_ewald_hessian.ax * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_full_summed_real_ewald.ay +=
              analytical_real_ewald_hessian.ay * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_full_summed_real_ewald.az +=
              analytical_real_ewald_hessian.az * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_full_summed_real_ewald.by +=
              analytical_real_ewald_hessian.by * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_full_summed_real_ewald.bz +=
              analytical_real_ewald_hessian.bz * boltzmann_weight_real_ewald;
          boltzmann_weighted_hessian_full_summed_real_ewald.cz +=
              analytical_real_ewald_hessian.cz * boltzmann_weight_real_ewald;

          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.ax +=
              (analytical_real_ewald_hessian.ax - interpolated_hessian_real_ewald.ax) *
              (analytical_real_ewald_hessian.ax - interpolated_hessian_real_ewald.ax) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.ay +=
              (analytical_real_ewald_hessian.ay - interpolated_hessian_real_ewald.ay) *
              (analytical_real_ewald_hessian.ay - interpolated_hessian_real_ewald.ay) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.az +=
              (analytical_real_ewald_hessian.az - interpolated_hessian_real_ewald.az) *
              (analytical_real_ewald_hessian.az - interpolated_hessian_real_ewald.az) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.by +=
              (analytical_real_ewald_hessian.by - interpolated_hessian_real_ewald.by) *
              (analytical_real_ewald_hessian.by - interpolated_hessian_real_ewald.by) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.bz +=
              (analytical_real_ewald_hessian.bz - interpolated_hessian_real_ewald.bz) *
              (analytical_real_ewald_hessian.bz - interpolated_hessian_real_ewald.bz) * boltzmann_weight_real_ewald;
          boltzmann_weighted_difference_squared_summed_real_ewald_hessian.cz +=
              (analytical_real_ewald_hessian.cz - interpolated_hessian_real_ewald.cz) *
              (analytical_real_ewald_hessian.cz - interpolated_hessian_real_ewald.cz) * boltzmann_weight_real_ewald;

          boltzmann_weighted_full_squared_summed_real_ewald_hessian.ax +=
              analytical_real_ewald_hessian.ax * analytical_real_ewald_hessian.ax * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_hessian.ay +=
              analytical_real_ewald_hessian.ay * analytical_real_ewald_hessian.ay * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_hessian.az +=
              analytical_real_ewald_hessian.az * analytical_real_ewald_hessian.az * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_hessian.by +=
              analytical_real_ewald_hessian.by * analytical_real_ewald_hessian.by * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_hessian.bz +=
              analytical_real_ewald_hessian.bz * analytical_real_ewald_hessian.bz * boltzmann_weight_real_ewald;
          boltzmann_weighted_full_squared_summed_real_ewald_hessian.cz +=
              analytical_real_ewald_hessian.cz * analytical_real_ewald_hessian.cz * boltzmann_weight_real_ewald;
        }
      }

      std::print(stream, "Testing VDW interpolation grid ({}x{}x{}) for {}\n", numberOfVDWGridPoints.x,
                 numberOfVDWGridPoints.y, numberOfVDWGridPoints.z, forceField.pseudoAtoms[index].name);
      std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "(Using {} points for testing)\n\n", numberOfGridTestPoints);

      std::print(stream, "Boltzmann average energy VDW (table):      {}\n",
                 gridTestRatio(boltzmann_weighted_energy_interpolated_summed_vdw, boltzmann_weight_summed_vdw));
      std::print(stream, "Boltzmann average energy VDW (full):       {}\n",
                 gridTestRatio(boltzmann_weighted_energy_full_summed_vdw, boltzmann_weight_summed_vdw));
      std::print(
          stream, "Boltzmann relative error:                  {}\n\n",
          std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw, boltzmann_weighted_full_squared_summed_vdw)));

      if (forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Tricubic ||
          forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Triquintic)
      {
        std::print(stream, "Boltzmann average gradient(x) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_vdw.x, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average gradient(x) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_vdw.x, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_gradient.x, boltzmann_weighted_full_squared_summed_vdw_gradient.x)));

        std::print(stream, "Boltzmann average gradient(y) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_vdw.y, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average gradient(y) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_vdw.y, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_gradient.y, boltzmann_weighted_full_squared_summed_vdw_gradient.y)));

        std::print(stream, "Boltzmann average gradient(z) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_vdw.z, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average gradient(z) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_vdw.z, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_gradient.z, boltzmann_weighted_full_squared_summed_vdw_gradient.z)));
      }

      if (forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Triquintic)
      {
        std::print(stream, "Boltzmann average hessian(ax) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.ax, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(ax) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.ax, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.ax, boltzmann_weighted_full_squared_summed_vdw_hessian.ax)));

        std::print(stream, "Boltzmann average hessian(ay) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.ay, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(ay) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.ay, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.ay, boltzmann_weighted_full_squared_summed_vdw_hessian.ay)));

        std::print(stream, "Boltzmann average hessian(az) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.az, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(az) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.az, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.az, boltzmann_weighted_full_squared_summed_vdw_hessian.az)));

        std::print(stream, "Boltzmann average hessian(by) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.by, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(by) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.by, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.by, boltzmann_weighted_full_squared_summed_vdw_hessian.by)));

        std::print(stream, "Boltzmann average hessian(bz) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.bz, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(bz) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.bz, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.bz, boltzmann_weighted_full_squared_summed_vdw_hessian.bz)));

        std::print(stream, "Boltzmann average hessian(cz) VDW (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_vdw.cz, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann average hessian(cz) VDW (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_vdw.cz, boltzmann_weight_summed_vdw));
        std::print(stream, "Boltzmann relative error:                  {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_vdw_hessian.cz, boltzmann_weighted_full_squared_summed_vdw_hessian.cz)));
      }

      if (!forceField.useCharge)
      {
        std::print(stream, "\n");
        std::flush(stream);
        continue;
      }

      std::print(stream, "Testing Coulomb interpolation grid ({}x{}x{}) for {}\n", numberOfCoulombGridPoints.x,
                 numberOfCoulombGridPoints.y, numberOfCoulombGridPoints.z, forceField.pseudoAtoms[index].name);
      std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
      std::print(stream, "(Using {} points for testing)\n\n", numberOfGridTestPoints);

      std::print(stream, "Boltzmann average energy Real Ewald (table):      {}\n",
                 gridTestRatio(boltzmann_weighted_energy_interpolated_summed_real_ewald, boltzmann_weight_summed_real_ewald));
      std::print(stream, "Boltzmann average energy Real Ewald (full):       {}\n",
                 gridTestRatio(boltzmann_weighted_energy_full_summed_real_ewald, boltzmann_weight_summed_real_ewald));
      std::print(stream, "Boltzmann relative error:                         {}\n\n",
                 std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald, boltzmann_weighted_full_squared_summed_real_ewald)));

      if (forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Tricubic ||
          forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Triquintic)
      {
        std::print(stream, "Boltzmann average gradient(x) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_real_ewald.x, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average gradient(x) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_real_ewald.x, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_gradient.x, boltzmann_weighted_full_squared_summed_real_ewald_gradient.x)));

        std::print(stream, "Boltzmann average gradient(y) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_real_ewald.y, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average gradient(y) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_real_ewald.y, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_gradient.y, boltzmann_weighted_full_squared_summed_real_ewald_gradient.y)));

        std::print(stream, "Boltzmann average gradient(z) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_interpolated_summed_real_ewald.z, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average gradient(z) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_gradient_full_summed_real_ewald.z, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_gradient.z, boltzmann_weighted_full_squared_summed_real_ewald_gradient.z)));
      }

      if (forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Triquintic)
      {
        std::print(stream, "Boltzmann average Hessian(ax) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.ax, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(ax) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.ax, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.ax, boltzmann_weighted_full_squared_summed_real_ewald_hessian.ax)));

        std::print(stream, "Boltzmann average Hessian(ay) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.ay, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(ay) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.ay, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.ay, boltzmann_weighted_full_squared_summed_real_ewald_hessian.ay)));

        std::print(stream, "Boltzmann average Hessian(az) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.az, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(az) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.az, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.az, boltzmann_weighted_full_squared_summed_real_ewald_hessian.az)));

        std::print(stream, "Boltzmann average Hessian(by) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.by, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(by) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.by, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.by, boltzmann_weighted_full_squared_summed_real_ewald_hessian.by)));

        std::print(stream, "Boltzmann average Hessian(bz) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.bz, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(bz) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.bz, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.bz, boltzmann_weighted_full_squared_summed_real_ewald_hessian.bz)));

        std::print(stream, "Boltzmann average Hessian(cz) Real Ewald (table): {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_interpolated_summed_real_ewald.cz, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann average Hessian(cz) Real Ewald (full):  {}\n",
                   gridTestRatio(boltzmann_weighted_hessian_full_summed_real_ewald.cz, boltzmann_weight_summed_real_ewald));
        std::print(stream, "Boltzmann relative error:                         {}\n\n",
                   std::sqrt(gridTestRatio(boltzmann_weighted_difference_squared_summed_real_ewald_hessian.cz, boltzmann_weighted_full_squared_summed_real_ewald_hessian.cz)));
      }

      std::print(stream, "\n");
      std::flush(stream);
    }
  }

  createEnergyBiasGrids(stream);
}

void System::createEnergyBiasGrids(std::ostream& stream, bool verbose)
{
  energyBiasGrids.assign(components.size(), std::nullopt);
  energyBiasReferenceFrameworkPositions.clear();
  energyBiasFrameworkMovesSinceRebuild = 0uz;

  bool anyRequested = false;
  for (std::size_t compId = 0; compId < components.size(); ++compId)
  {
    if (componentUsesEnergyBias(compId))
    {
      anyRequested = true;
      break;
    }
  }
  if (!anyRequested) return;

  if (!framework.has_value())
  {
    throw std::runtime_error("[EnergyBiasGrid]: 'UseEnergyBias' requires a Framework system");
  }

  const std::span<const Atom> fwAtoms = spanOfFrameworkAtoms();
  if (usesMBX())
  {
    ensureCurrentMBXFrameworkEnergy(mbxHost());
  }

  const MCCellList& fwCells = frameworkCellList();
  const MCCellList* activeFwCellList = (fwCells.enabled && fwCells.valid) ? &fwCells : nullptr;
  for (std::size_t compId = 0; compId < components.size(); ++compId)
  {
    if (!componentUsesEnergyBias(compId)) continue;
    if (components[compId].atoms.empty()) continue;

    EnergyBiasGrid grid{};
    grid.build(stream, EnergyBiasGrid::BuildInput{
                           .hasExternalField = hasExternalField,
                           .forceField = forceField,
                           .superCellBox = simulationBox,
                           .framework = framework.value(),
                           .frameworkAtoms = fwAtoms,
                           .frameworkCellList = activeFwCellList,
                           .interpolationGrids = interpolationGrids,
                           .externalFieldInterpolationGrid = externalFieldInterpolationGrid,
                           .allComponents = components,
                           .componentId = compId,
                           .netChargeFramework = netChargeFramework,
                           .beta = beta,
                           .usesMBX = usesMBX(),
                           .mbxFlexibleWater = mbx.flexibleWater,
                           .mbxSettings = mbx.settings,
                           .mbxFrameworkPermanentEnergy = mbx.frameworkPermanentEnergy,
                           .settings = energyBiasSettings,
                           .hasDynamicFramework = static_cast<bool>(uffHost) || framework->hasMobileAtoms(),
                           .verbose = verbose});
    energyBiasGrids[compId] = std::move(grid);
  }

  energyBiasReferenceBox = simulationBox;
  energyBiasReferenceFrameworkPositions.resize(fwAtoms.size());
  for (std::size_t i = 0; i < fwAtoms.size(); ++i)
  {
    energyBiasReferenceFrameworkPositions[i] = fwAtoms[i].position;
  }

  if (verbose)
  {
    std::flush(stream);
  }
}

bool System::energyBiasGridsFollowHost() const
{
  return framework.has_value() && energyBiasSettings.rebuildEveryFrameworkMoves == 1uz &&
         std::ranges::any_of(energyBiasGrids,
                             [](const std::optional<EnergyBiasGrid>& g) { return g.has_value() && !g->empty(); });
}

bool System::makesSameEnergyBiasGridsAs(const System& reference) const
{
  return beta == reference.beta && soluteTemperingLambda == reference.soluteTemperingLambda &&
         energyBiasSettings == reference.energyBiasSettings &&
         componentEnergyBiasEnabled == reference.componentEnergyBiasEnabled;
}

bool System::hasHostOfEnergyBiasGrids(const System& holder) const
{
  return !(simulationBox != holder.energyBiasReferenceBox) &&
         std::ranges::equal(spanOfFrameworkAtoms(), holder.energyBiasReferenceFrameworkPositions, {},
                            [](const Atom& atom) { return atom.position; });
}

void System::synchronizeEnergyBiasGridsWithHost()
{
  if (!energyBiasGridsFollowHost() || hasHostOfEnergyBiasGrids(*this)) return;
  std::ostringstream discard;
  createEnergyBiasGrids(discard, false);
  ++energyBiasRebuildCount;
}

void System::maybeRebuildEnergyBiasGridsAfterFrameworkMove()
{
  const bool anyActive = std::ranges::any_of(
      energyBiasGrids, [](const std::optional<EnergyBiasGrid>& g) { return g.has_value() && !g->empty(); });
  if (!anyActive || !framework.has_value()) return;

  ++energyBiasFrameworkMovesSinceRebuild;
  const std::size_t rebuildEvery = energyBiasSettings.rebuildEveryFrameworkMoves.value_or(25uz);
  // A map rebuilt now and then is a function of an earlier host, not of the current state. Each map by itself
  // gives an exact insertion and deletion, but which map is in use is then correlated with the guests through the
  // host they shared, and a choice among exact kernels that depends on the state does not keep the distribution.
  // During production the map is therefore a function of the current host (rebuilt at every accepted move,
  // 'EnergyBiasRebuildEvery' 1) or fixed as built at the start of production.
  if (energyBiasGridsFixed)
  {
    if (rebuildEvery == 1uz)
    {
      std::ostringstream discard;
      createEnergyBiasGrids(discard, false);
      ++energyBiasRebuildCount;
    }
    return;
  }
  // Adapting the map from the host it visited is allowed only in a stage that is not sampled: the initialization
  // and equilibration of the drivers that call 'fixEnergyBiasGridsForProduction' when production starts. In any
  // other driver (parallel tempering, reweighted histograms, parallel TMMC, ...) every cycle may be sampled, so the
  // map stays as built unless it follows the current host ('EnergyBiasRebuildEvery' 1).
  if (!energyBiasAdaptationAllowed)
  {
    if (rebuildEvery == 1uz)
    {
      std::ostringstream discard;
      createEnergyBiasGrids(discard, false);
      ++energyBiasRebuildCount;
    }
    return;
  }
  // 'EnergyBiasRebuildEvery' 0: the startup map is kept, whatever the host does.
  if (rebuildEvery == 0uz) return;
  bool shouldRebuild = energyBiasFrameworkMovesSinceRebuild >= rebuildEvery;

  // Also trigger an immediate rebuild if a large structural transition occurred (e.g. gate-opening / linker swing or
  // >= 5% volume change).
  if (!shouldRebuild && energyBiasReferenceBox.volume > 0.0)
  {
    const double relVolDiff =
        std::abs(simulationBox.volume - energyBiasReferenceBox.volume) / energyBiasReferenceBox.volume;
    if (relVolDiff >= 0.05)
    {
      shouldRebuild = true;
    }
  }

  if (!shouldRebuild && energyBiasSettings.rebuildRMSDrift > 0.0 && (framework->hasMobileAtoms() || uffHost))
  {
    const std::span<const Atom> fwAtoms = spanOfFrameworkAtoms();
    if (fwAtoms.size() == energyBiasReferenceFrameworkPositions.size() && !fwAtoms.empty())
    {
      double sumSq = 0.0;
      std::size_t mobileCount = 0uz;
      const std::size_t fixedCount = uffHost ? 0uz : framework->numberOfFixedAtoms();
      for (std::size_t i = fixedCount; i < fwAtoms.size(); ++i)
      {
        const double3 dr = simulationBox.applyPeriodicBoundaryConditions(fwAtoms[i].position -
                                                                         energyBiasReferenceFrameworkPositions[i]);
        sumSq += double3::dot(dr, dr);
        ++mobileCount;
      }
      if (mobileCount > 0uz)
      {
        const double rmsDrift = std::sqrt(sumSq / static_cast<double>(mobileCount));
        if (rmsDrift >= energyBiasSettings.rebuildRMSDrift)
        {
          shouldRebuild = true;
        }
      }
    }
  }

  if (shouldRebuild)
  {
    std::ostringstream discard;
    createEnergyBiasGrids(discard, false);
    ++energyBiasRebuildCount;
  }
}

void System::fixEnergyBiasGridsForProduction()
{
  if (energyBiasGridsFixed) return;
  energyBiasGridsFixed = true;
  const bool anyActive = std::ranges::any_of(
      energyBiasGrids, [](const std::optional<EnergyBiasGrid>& g) { return g.has_value() && !g->empty(); });
  // (a host that moved since the last rebuild: the fixed map starts from the equilibrated host; with
  // 'EnergyBiasRebuildEvery' 0 the startup map is kept)
  const bool staticMap = energyBiasSettings.rebuildEveryFrameworkMoves.value_or(25uz) == 0uz;
  if (anyActive && framework.has_value() && !staticMap && energyBiasFrameworkMovesSinceRebuild > 0uz)
  {
    std::ostringstream discard;
    createEnergyBiasGrids(discard, false);
    ++energyBiasRebuildCount;
  }
}
