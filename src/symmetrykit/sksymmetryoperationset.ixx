module;

export module sksymmetryoperationset;

import std;

import skdefinitions;
import skseitzmatrix;
import skrotationmatrix;
import sktransformationmatrix;
import sksymmetrycell;

export struct SKSymmetryOperationSet
{
  std::vector<SKSeitzMatrix> operations;
  // (a set of operations as given has no centring of its own: primitive. No constructor set the member, and a
  // copy of the set, as 'fullSeitzMatrices' returns, read it without a value.)
  Centring centring{Centring::primitive};

  SKSymmetryOperationSet();
  SKSymmetryOperationSet(std::vector<SKSeitzMatrix> operations);

  inline std::size_t size() { return this->operations.size(); }

  SKSymmetryOperationSet fullSeitzMatrices();
  const std::vector<SKRotationMatrix> rotations() const;
  const std::vector<SKRotationMatrix> properRotations() const;

  const SKSymmetryOperationSet changedBasis(SKTransformationMatrix transformationMatrix) const;
  const SKSymmetryOperationSet addingCenteringOperations(Centring centering) const;
};
