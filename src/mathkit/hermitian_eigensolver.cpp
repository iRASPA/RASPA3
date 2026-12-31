module;

#ifdef BLAS_ILP64
using blas_int = long long;
#else
using blas_int = int;
#endif

extern "C"
{
  void zheevd_(char* jobz, char* uplo, blas_int* n, double* a, blas_int* lda, double* w, double* work, blas_int* lwork,
               double* rwork, blas_int* lrwork, blas_int* iwork, blas_int* liwork, blas_int* info);
}

module hermitian_eigensolver;

import std;

import finite_value;

HermitianEigenSystem diagonalizeHermitian(std::span<const std::complex<double>> matrix, std::size_t size,
                                          bool computeEigenvectors)
{
  // (The extent was compared with size * size, which wraps: with LAPACK integers of 64 bits an empty span passed
  // for a matrix of size 2^32, and the loop below read and wrote beyond it.)
  if (size == 0 ? !matrix.empty() : (matrix.size() / size != size || matrix.size() % size != 0))
  {
    throw std::invalid_argument("diagonalizeHermitian: matrix extent does not match size");
  }
  if (size == 0)
  {
    return {};
  }
  if (size > static_cast<std::size_t>(std::numeric_limits<blas_int>::max()))
  {
    throw std::overflow_error("diagonalizeHermitian: matrix is too large for the configured LAPACK integer type");
  }
  // The workspace of the eigenvectors, 2 n^2 + 5 n + 1 reals, has to be counted in the LAPACK integer type, which
  // LAPACK does itself in the size query (from n = 32768 on with 32-bit integers it overflowed). This is found
  // before anything of that size is allocated or copied.
  const double nn = static_cast<double>(size);
  if (computeEigenvectors &&
      2.0 * nn * nn + 5.0 * nn + 1.0 > static_cast<double>(std::numeric_limits<blas_int>::max()))
  {
    throw std::overflow_error("diagonalizeHermitian: the workspace is too large for the configured LAPACK integer type");
  }

  HermitianEigenSystem result{
      .size = size,
      .eigenvalues = std::vector<double>(size),
      .eigenvectors = std::vector<std::complex<double>>(computeEigenvectors ? size * size : std::size_t{0})};

  // In eigenvalues-only mode LAPACK still overwrites the input matrix, so use scratch storage instead of
  // the (empty) eigenvector array.
  std::vector<std::complex<double>> scratch;
  std::complex<double>* storage = result.eigenvectors.data();
  if (!computeEigenvectors)
  {
    scratch.resize(size * size);
    storage = scratch.data();
  }

  // The mean of two numbers, each halved before the sum: the sum of two finite parts near the largest number is an
  // infinity, and a matrix of such entries was refused as not finite. The halves are read back from volatile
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
  // Hermitize into column-major storage: a[row + size*column] = 0.5 (M[row][column] + conj(M[column][row])).
  // LAPACK reads the upper triangle (row <= column): only that half is filled, column by column at stride one.
  // Both parts of every entry are tested as they were given, and not the mean: under -ffast-math the mean is
  // arithmetic that the compiler simplifies on the assumption that no infinity and no NaN occurs. The imaginary
  // part of a diagonal entry, half the difference of a number and itself, was nought before it was tested, and a
  // matrix with an infinity or a NaN there was diagonalized as if it were finite. A diagonal entry of the
  // Hermitian part is the real part of the one given, and is copied.
  for (std::size_t column = 0; column < size; ++column)
  {
    for (std::size_t row = 0; row <= column; ++row)
    {
      const std::complex<double> upper = matrix[row * size + column];
      const std::complex<double> lower = matrix[column * size + row];
      if (!isFiniteValue(upper.real()) || !isFiniteValue(upper.imag()) || !isFiniteValue(lower.real()) ||
          !isFiniteValue(lower.imag()))
      {
        throw std::runtime_error("diagonalizeHermitian: matrix contains a non-finite value");
      }
      storage[row + size * column] =
          row == column ? std::complex<double>(upper.real(), 0.0)
                        : std::complex<double>(meanOf(upper.real(), lower.real()), meanOf(upper.imag(), -lower.imag()));
    }
  }

  char jobz = computeEigenvectors ? 'V' : 'N';
  char uplo = 'U';
  blas_int n = static_cast<blas_int>(size);
  blas_int lda = n;
  blas_int info = 0;
  blas_int lwork = -1;
  blas_int lrwork = -1;
  blas_int liwork = -1;
  double workQuery[2] = {0.0, 0.0};
  double rworkQuery = 0.0;
  blas_int iworkQuery = 0;
  double* a = reinterpret_cast<double*>(storage);
  zheevd_(&jobz, &uplo, &n, a, &lda, result.eigenvalues.data(), workQuery, &lwork, &rworkQuery, &lrwork, &iworkQuery,
          &liwork, &info);
  if (info != 0)
  {
    throw std::runtime_error(std::format("LAPACK zheevd workspace query failed with info={}", info));
  }

  lwork = static_cast<blas_int>(workQuery[0]);
  lrwork = static_cast<blas_int>(rworkQuery);
  liwork = iworkQuery;
  std::vector<std::complex<double>> work(static_cast<std::size_t>(lwork));
  std::vector<double> rwork(static_cast<std::size_t>(lrwork));
  std::vector<blas_int> iwork(static_cast<std::size_t>(liwork));
  zheevd_(&jobz, &uplo, &n, a, &lda, result.eigenvalues.data(), reinterpret_cast<double*>(work.data()), &lwork,
          rwork.data(), &lrwork, iwork.data(), &liwork, &info);
  if (info < 0)
  {
    throw std::invalid_argument(std::format("LAPACK zheevd received an invalid argument at position {}", -info));
  }
  if (info > 0)
  {
    throw std::runtime_error(std::format("LAPACK zheevd failed to converge (info={})", info));
  }
  return result;
}
