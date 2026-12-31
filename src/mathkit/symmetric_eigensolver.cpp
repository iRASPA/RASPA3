module;

#ifdef BLAS_ILP64
using blas_int = long long;
#else
using blas_int = int;
#endif

extern "C"
{
  void dsyevd_(char *jobz, char *uplo, blas_int *n, double *a, blas_int *lda, double *w, double *work,
               blas_int *lwork, blas_int *iwork, blas_int *liwork, blas_int *info);
}

module symmetric_eigensolver;

import std;

import finite_value;

SymmetricEigenSystem diagonalizeSymmetric(std::span<const double> matrix, std::size_t size)
{
  // (The extent was compared with size * size, which wraps: with LAPACK integers of 64 bits an empty span passed
  // for a matrix of size 2^32, and the loop below read and wrote beyond it.)
  if (size == 0 ? !matrix.empty() : (matrix.size() / size != size || matrix.size() % size != 0))
  {
    throw std::invalid_argument("diagonalizeSymmetric: matrix extent does not match size");
  }
  if (size == 0)
  {
    return {};
  }
  if (size > static_cast<std::size_t>(std::numeric_limits<blas_int>::max()))
  {
    throw std::overflow_error("diagonalizeSymmetric: matrix is too large for the configured LAPACK integer type");
  }
  // The workspace of the eigenvectors, 2 n^2 + 6 n + 1, has to be counted in the LAPACK integer type, which LAPACK
  // does itself in the size query (from n = 32768 on with 32-bit integers it overflowed). This is found before
  // anything of that size is allocated or copied.
  const double nn = static_cast<double>(size);
  if (2.0 * nn * nn + 6.0 * nn + 1.0 > static_cast<double>(std::numeric_limits<blas_int>::max()))
  {
    throw std::overflow_error("diagonalizeSymmetric: the workspace is too large for the configured LAPACK integer type");
  }

  SymmetricEigenSystem result{.size = size, .eigenvalues = std::vector<double>(size),
                              .eigenvectors = std::vector<double>(size * size)};
  // The mean of two entries, each halved before the sum: the sum of two finite entries near the largest number is
  // an infinity, and a matrix of such entries was refused as not finite. The halves are read back from volatile
  // copies: this file is compiled with -ffast-math, under which the sum of two halves is written as half the sum
  // again.
  const auto meanOf = [](double first, double second)
  {
    volatile double halfOfFirst = 0.5 * first;
    volatile double halfOfSecond = 0.5 * second;
    const double a = halfOfFirst;
    const double b = halfOfSecond;
    return a + b;
  };
  // A symmetric matrix has the same values under row-major/column-major reinterpretation.
  // Copy explicitly while symmetrizing to avoid propagating small assembly asymmetries.
  // LAPACK reads the upper triangle (row <= column) of the column-major array: only that half is filled, column
  // by column at stride one; the symmetrized value takes both triangles of the input in.
  // Every entry is tested as it was given, and not the mean: under -ffast-math the mean is arithmetic that the
  // compiler simplifies on the assumption that no infinity and no NaN occurs (the Hermitian solver lost the
  // imaginary part of a diagonal entry that way). A diagonal entry is its own mean and is copied.
  for (std::size_t column = 0; column < size; ++column)
  {
    for (std::size_t row = 0; row <= column; ++row)
    {
      const double upper = matrix[row * size + column];
      const double lower = matrix[column * size + row];
      if (!isFiniteValue(upper) || !isFiniteValue(lower))
      {
        throw std::runtime_error("diagonalizeSymmetric: matrix contains a non-finite value");
      }
      result.eigenvectors[row + size * column] = row == column ? upper : meanOf(upper, lower);
    }
  }

  char jobz = 'V';
  char uplo = 'U';
  blas_int n = static_cast<blas_int>(size);
  blas_int lda = n;
  blas_int info = 0;
  blas_int lwork = -1;
  blas_int liwork = -1;
  double workQuery = 0.0;
  blas_int iworkQuery = 0;
  dsyevd_(&jobz, &uplo, &n, result.eigenvectors.data(), &lda, result.eigenvalues.data(), &workQuery, &lwork,
          &iworkQuery, &liwork, &info);
  if (info != 0)
  {
    throw std::runtime_error(std::format("LAPACK dsyevd workspace query failed with info={}", info));
  }

  lwork = static_cast<blas_int>(workQuery);
  liwork = iworkQuery;
  std::vector<double> work(static_cast<std::size_t>(lwork));
  std::vector<blas_int> iwork(static_cast<std::size_t>(liwork));
  dsyevd_(&jobz, &uplo, &n, result.eigenvectors.data(), &lda, result.eigenvalues.data(), work.data(), &lwork,
          iwork.data(), &liwork, &info);
  if (info < 0)
  {
    throw std::invalid_argument(std::format("LAPACK dsyevd received an invalid argument at position {}", -info));
  }
  if (info > 0)
  {
    throw std::runtime_error(std::format("LAPACK dsyevd failed to converge (info={})", info));
  }
  return result;
}
