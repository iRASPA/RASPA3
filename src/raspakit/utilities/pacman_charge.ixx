module;

export module pacman_charge;

import std;

import atom;
import forcefield;
import simulationbox;

// "PACMAN: A Robust Partial Atomic Charge Predicter for Nanoporous Materials
//  Based on Crystal Graph Convolution Networks"
// Guobin Zhao and Yongchul G. Chung
// Journal of Chemical Theory and Computation, 20(12), 5368-5380, 2024
// https://doi.org/10.1021/acs.jctc.4c00434

export namespace PACMANCharge
{
enum class Model : std::size_t
{
  DDEC6 = 0,
  Bader = 1,
  CM5 = 2,
  REPEAT = 3
};

std::optional<Model> modelFromString(std::string_view value);
std::string_view modelName(Model model);

/**
 * \brief Computes PACMAN partial atomic charges for unit-cell atoms in fractional coordinates.
 *
 * Evaluates the trained SemiFullGN crystal graph convolutional neural network for the requested
 * PACMAN charge model (DDEC6, Bader, CM5, or REPEAT), applies PACMAN's two-stage atom-type charge
 * grouping and charge-neutrality projection, and writes the resulting partial charges into
 * \c fractionalFrameworkAtoms[i].charge.
 */
void computePACMANChargesFractional(const ForceField &forceField, const SimulationBox &simulationBox,
                                    std::span<Atom> fractionalFrameworkAtoms, Model model = Model::DDEC6);

/**
 * \brief Computes PACMAN partial atomic charges for unit-cell atoms in Cartesian coordinates.
 */
void computePACMANCharges(const ForceField &forceField, const SimulationBox &simulationBox,
                          std::span<Atom> cartesianFrameworkAtoms, Model model = Model::DDEC6);
}  // namespace PACMANCharge
