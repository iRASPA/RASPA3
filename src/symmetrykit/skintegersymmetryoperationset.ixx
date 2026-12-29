module;

export module skintegersymmetryoperationset;

import std;

import int3;
import int3x3;
import double3;
import double3x3;
import skdefinitions;
import skseitzintegermatrix;
import skasymmetricunit;

export struct SKIntegerSymmetryOperationSet
{
  std::unordered_set<SKSeitzIntegerMatrix, SKSeitzIntegerMatrix::hashFunction> operations;
  // (a set of operations as given has no centring of its own: primitive. No constructor set the member, and a
  // copy of the set, as 'fullSeitzMatrices' returns, read it without a value.)
  Centring centring{Centring::primitive};

  SKIntegerSymmetryOperationSet();
  // SKIntegerSymmetryOperationSet(std::unordered_set<SKSeitzIntegerMatrix> &operations);
  SKIntegerSymmetryOperationSet(std::vector<SKSeitzIntegerMatrix> operations);

  inline std::size_t size() { return operations.size(); }
  SKIntegerSymmetryOperationSet fullSeitzMatrices();

  std::vector<std::tuple<double3, std::size_t, double>> symmetrize(
      double3x3 lattice, const std::vector<std::tuple<double3, std::size_t, double>>& atoms, double symmetryPrecision);
  std::vector<std::tuple<double3, std::size_t, double>> asymmetricAtoms(
      const SKAsymmetricUnit& asymmetricUnit, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
      double3x3 lattice, bool allowPartialOccupancies, double symmetryPrecision);
};
