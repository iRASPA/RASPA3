module;

module ringmatrix;

import std;

import ring;
import int3x3;

// The entries are ints, but every update of the Hermite normal form is formed in 64 bits and checked on the way
// back: its entries can grow, and an int that wrapped gave a wrong transformation without any sign of it.
int narrowed(std::int64_t value)
{
  if (value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max())
  {
    throw std::overflow_error("RingMatrix: an entry of the Hermite or Smith normal form does not fit in an int\n");
  }
  return static_cast<int>(value);
}

std::int64_t wide(int value) { return static_cast<std::int64_t>(value); }
std::int64_t wide(std::int64_t value) { return value; }

template <typename T>
int sign(T val)
{
  return (T(0) < val) - (val < T(0));
}

RingMatrix::RingMatrix(std::size_t rows, std::size_t columns, int initialValue)
    : _rows(rows), _columns(columns), _grid(rows * columns, initialValue)
{
}

RingMatrix RingMatrix::createRandomRingMatrix(std::size_t rows, std::size_t columns, int limit)
{
  RingMatrix m = RingMatrix(rows, columns, 0);

  for (std::size_t i = 0; i < rows; i++)
  {
    for (std::size_t j = 0; j < columns; j++)
    {
      m(i, j) = (std::rand() % (2 * limit + 1)) - limit;
    }
  }
  return m;
}

RingMatrix::RingMatrix(std::size_t rows, std::size_t columns, std::vector<std::vector<int>> data)
    : _rows(rows), _columns(columns), _grid(rows * columns, 0)
{
  // entries beyond the matrix are dropped: an extra column would otherwise wrap into the next row
  for (std::size_t i = 0; i < std::min(rows, data.size()); i++)
  {
    for (std::size_t j = 0; j < std::min(columns, data[i].size()); j++)
    {
      (*this)(i, j) = data[i][j];
    }
  }
}

RingMatrix::RingMatrix(int3x3 t1, int3x3 t2, int3x3 t3)
{
  _columns = 3;
  _rows = 9;
  _grid = std::vector<int>(_rows * _columns);

  for (std::size_t row = 0; row < 3; row++)
  {
    for (std::size_t column = 0; column < 3; column++)
    {
      (*this)(row + 0 * 3, column) = t1.mm[column][row];
    }
  }
  for (std::size_t row = 0; row < 3; row++)
  {
    for (std::size_t column = 0; column < 3; column++)
    {
      (*this)(row + 1 * 3, column) = t2.mm[column][row];
    }
  }
  for (std::size_t row = 0; row < 3; row++)
  {
    for (std::size_t column = 0; column < 3; column++)
    {
      (*this)(row + 2 * 3, column) = t3.mm[column][row];
    }
  }
}

RingMatrix RingMatrix::transposed()
{
  RingMatrix result = RingMatrix(this->_columns, this->_rows, 0);
  for (std::size_t i = 0; i < this->_rows; i++)
  {
    for (std::size_t j = 0; j < this->_columns; j++)
    {
      result(j, i) = (*this)(i, j);
    }
  }
  return result;
}

void RingMatrix::swapColumns(std::size_t a, std::size_t b)
{
  for (std::size_t i = 0; i < this->_rows; i++)
  {
    int temp = (*this)(i, a);
    (*this)(i, a) = (*this)(i, b);
    (*this)(i, b) = temp;
  }
}

// MARK: - HermiteNormalForm

RingMatrix RingMatrix::submatrix(std::size_t startRow, std::size_t startColumn, std::size_t numberOfRows,
                                 std::size_t numberOfColumns)
{
  RingMatrix matrix = RingMatrix(numberOfRows, numberOfColumns, 0);
  for (std::size_t i = 0; i < numberOfRows; i++)
  {
    for (std::size_t j = 0; j < numberOfColumns; j++)
    {
      matrix(i, j) = (*this)(i + startRow, j + startColumn);
    }
  }

  return matrix;
}

void RingMatrix::assignSubmatrix(std::size_t startRow, std::size_t startColumn, RingMatrix replacement)
{
  for (std::size_t i = 0; i < replacement._rows; i++)
  {
    for (std::size_t j = 0; j < replacement._columns; j++)
    {
      (*this)(startRow + i, startColumn + j) = replacement(i, j);
    }
  }
}

RingMatrix RingMatrix::zeros(std::size_t rows, std::size_t columns) { return RingMatrix(rows, columns, 0); }

RingMatrix RingMatrix::ones(std::size_t rows, std::size_t columns) { return RingMatrix(rows, columns, 1); }

/* Creates a (square) identity RingMatrix. */
RingMatrix RingMatrix::identity(std::size_t size)
{
  RingMatrix m = RingMatrix::zeros(size, size);
  for (std::size_t i = 0; i < size; i++)
  {
    m(i, i) = 1;
  }
  return m;
}

// Hermite Normal Form
// ====================================================================================

std::tuple<RingMatrix, RingMatrix, std::vector<std::size_t>> RingMatrix::HermiteNormalForm()
{
  // Create larger matrix
  RingMatrix Apad = RingMatrix(this->_rows + 2, this->_columns + 2, 0);
  Apad(0, 0) = 1;
  Apad(this->_rows + 1, this->_columns + 1) = 1;
  Apad.assignSubmatrix(1, 1, *this);

  std::vector<std::size_t> rp = {0};
  std::size_t r = 0;

  // Create transformation matrix
  RingMatrix QQ = RingMatrix::identity(this->_rows + 2);
  RingMatrix CC = RingMatrix::identity(this->_rows + 2);

  // Begin computing the HNF
  for (std::size_t j = 1; j < Apad._columns; j++)
  {
    // Search for next rank increase
    bool found = false;
    for (std::size_t k = (r + 1); k < Apad._rows; k++)
    {
      // the products are formed in 64 bits: in int they wrap for entries above 46340, and a wrapped product
      // that happens to agree (65536 * 65536 wraps to 0) hides a rank increase
      if (static_cast<std::int64_t>(Apad(r, rp[r])) * Apad(k, j) !=
          static_cast<std::int64_t>(Apad(r, j)) * Apad(k, rp[r]))
      {
        found = true;
      }
    }

    // Found something?
    if (found)
    {
      // Increase rank
      rp.push_back(j);
      r += 1;

      // Do column reduction
      // (Q: RingMatrix, C: RingMatrix, Apad: RingMatrix)
      std::tuple<RingMatrix, RingMatrix, RingMatrix> columnReduction = ColumnReduction(Apad, rp[r - 1], rp[r], r - 1);
      Apad = std::get<2>(columnReduction);

      // Update CC
      for (std::size_t i = (r + 1); i < std::get<1>(columnReduction)._columns; i++)
      {
        CC(r, i) = std::get<1>(columnReduction)(r, i);
      }
      // Update QQ to QQ * C^{-1}
      for (std::size_t l = (r + 1); l < std::get<1>(columnReduction)._columns; l++)
      {
        if (std::get<1>(columnReduction)(r, l) != 0)
        {
          for (std::size_t i = 0; i < QQ._rows; i++)
          {
            QQ(i, l) = narrowed(wide(QQ(i, l)) - wide(std::get<1>(columnReduction)(r, l)) * QQ(i, r));
          }
        }
      }
      // Update QQ to C * QQ
      for (std::size_t i = (r + 1); i < std::get<1>(columnReduction)._columns; i++)
      {
        if (std::get<1>(columnReduction)(r, i) != 0)
        {
          for (std::size_t k = 0; k < QQ._rows; k++)
          {
            QQ(r, k) = narrowed(wide(QQ(r, k)) + wide(std::get<1>(columnReduction)(r, i)) * QQ(i, k));
          }
        }
      }
      // Update QQ to Q * QQ
      for (std::size_t i = 0; i < QQ._rows; i++)
      {
        if (i != r - 1 && i != r)
        {
          for (std::size_t l = 0; l < QQ._columns; l++)
          {
            QQ(i, l) = narrowed(wide(QQ(i, l)) + wide(std::get<0>(columnReduction)(i, r - 1)) * QQ(r - 1, l) +
                                wide(std::get<0>(columnReduction)(i, r)) * QQ(r, l));
          }
        }
      }
      int a = std::get<0>(columnReduction)(r - 1, r - 1);
      int b = std::get<0>(columnReduction)(r - 1, r);
      int c = std::get<0>(columnReduction)(r, r - 1);
      int d = std::get<0>(columnReduction)(r, r);
      for (std::size_t l = 0; l < QQ._columns; l++)
      {
        int temp1 = narrowed(wide(a) * QQ(r - 1, l) + wide(b) * QQ(r, l));
        int temp2 = narrowed(wide(c) * QQ(r - 1, l) + wide(d) * QQ(r, l));
        QQ(r - 1, l) = temp1;
        QQ(r, l) = temp2;
      }
    }
  }

  // Compute the transformation matrix
  RingMatrix T = QQ * CC;

  // Extract the necessary matrices
  RingMatrix TT = RingMatrix(_rows, _rows, 0);

  // The inner block of the padded transformation, rows and columns 1 .. rows: the same rows as the block of the
  // padded matrix that is returned as H below, so that T A = H holds row by row, and a unimodular matrix (the
  // border rows and columns of the padded transformation are those of the identity up to the pivot of the bottom
  // border). Leaving out the row of the bottom-border pivot and taking the last row of the padded transformation
  // in its place also gave T A = H, both rows belonging to zero rows of H, but a T that is no change of basis: its
  // determinant was not +1 or -1 for most matrices with more rows than their rank, and for some of full rank.
  TT.assignSubmatrix(0, 0, T.submatrix(1, 1, _rows, _rows));
  RingMatrix AA = Apad.submatrix(1, 1, _rows, _columns);

  // Extract rank profile  FIX
  rp = std::vector<std::size_t>(
      rp.begin() + 1,
      rp.begin() + static_cast<std::vector<std::size_t>::difference_type>(r));  // rp = Array(rp[1..<r])

  for (std::size_t i = 0; i < rp.size(); i++)
  {
    rp[i] -= 1;
  }
  return std::make_tuple(TT, AA, rp);
}

std::tuple<RingMatrix, RingMatrix, RingMatrix> RingMatrix::ColumnReduction(RingMatrix A1, std::size_t col_1,
                                                                           std::size_t col_2, std::size_t row_start)
{
  RingMatrix A = A1;
  std::size_t n = A._rows;
  std::size_t m = A._columns;

  // Apply conditioning subroutine
  std::pair<std::vector<int>, std::vector<int>> conditioning = Conditioning(A, col_1, col_2, row_start);

  // Initialize C
  RingMatrix C = RingMatrix::identity(n);

  for (std::size_t j = 0; j < conditioning.second.size(); j++)
  {
    C(row_start + 1, row_start + 2 + j) = conditioning.second[j];
  }
  // Transform A
  for (std::size_t j = col_1; j < m; j++)
  {
    std::int64_t v = A(row_start + 1, j);
    for (std::size_t i = 0; i < conditioning.second.size(); i++)
    {
      v += wide(conditioning.second[i]) * A(row_start + 2 + i, j);
    }
    A(row_start + 1, j) = narrowed(v);
  }

  // Compute Q transform
  // (t1: Int, m1: Int, m2: Int)
  std::tuple<int, int, int> extendedGCD =
      Ring::extendedGreatestCommonDivisor(A(row_start, col_1), A(row_start + 1, col_1));

  int s = sign(static_cast<std::int64_t>(A(row_start, col_1)) * A(row_start + 1, col_2) -
               static_cast<std::int64_t>(A(row_start, col_2)) * A(row_start + 1, col_1));
  RingMatrix Q = RingMatrix::identity(n);
  int q1 = narrowed(-wide(s) * A(row_start + 1, col_1) / std::get<0>(extendedGCD));
  int q2 = narrowed(wide(s) * A(row_start, col_1) / std::get<0>(extendedGCD));
  Q(row_start, row_start) = std::get<1>(extendedGCD);
  Q(row_start, row_start + 1) = std::get<2>(extendedGCD);
  Q(row_start + 1, row_start) = q1;
  Q(row_start + 1, row_start + 1) = q2;

  // Transform A
  int v = narrowed(wide(std::get<1>(extendedGCD)) * A(row_start, col_2) +
                   wide(std::get<2>(extendedGCD)) * A(row_start + 1, col_2));
  int t2 = narrowed(wide(q1) * A(row_start, col_2) + wide(q2) * A(row_start + 1, col_2));
  A(row_start, col_1) = std::get<0>(extendedGCD);
  A(row_start, col_2) = v;
  A(row_start + 1, col_1) = 0;
  A(row_start + 1, col_2) = t2;
  for (std::size_t j = (col_1 + 1); j < m; j++)
  {
    if (j != col_2)
    {
      int v1 = narrowed(wide(std::get<1>(extendedGCD)) * A(row_start, j) +
                        wide(std::get<2>(extendedGCD)) * A(row_start + 1, j));
      int v2 = narrowed(wide(q1) * A(row_start, j) + wide(q2) * A(row_start + 1, j));
      A(row_start, j) = v1;
      A(row_start + 1, j) = v2;
    }
  }

  // Clean up above
  for (std::size_t i = 0; i < row_start; i++)
  {
    const std::int64_t s1 = -wide(Ring::floorDivision(A(i, col_1), std::get<0>(extendedGCD)));
    for (std::size_t j = col_1; j < m; j++)
    {
      A(i, j) = narrowed(wide(A(i, j)) + wide(s1) * A(row_start, j));
    }
    const std::int64_t s2 = -wide(Ring::floorDivision(A(i, col_2), t2));
    for (std::size_t j = col_1; j < m; j++)
    {
      A(i, j) = narrowed(wide(A(i, j)) + wide(s2) * A(row_start + 1, j));
    }
    for (std::size_t j = 0; j < n; j++)
    {
      int temp = narrowed(wide(Q(i, j)) + wide(s1) * Q(row_start, j) + wide(s2) * Q(row_start + 1, j));
      Q(i, j) = temp;
    }
  }

  // Clean up below
  for (std::size_t i = (row_start + 2); i < n; i++)
  {
    // assert A[i, col_1] % t1 == 0
    const std::int64_t s1 = -wide(Ring::floorDivision(A(i, col_1), std::get<0>(extendedGCD)));
    for (std::size_t j = col_1; j < m; j++)
    {
      A(i, j) = narrowed(wide(A(i, j)) + wide(s1) * A(row_start, j));
    }
    const std::int64_t s2 = -wide(Ring::floorDivision(A(i, col_2), t2));
    for (std::size_t j = col_1; j < m; j++)
    {
      A(i, j) = narrowed(wide(A(i, j)) + wide(s2) * A(row_start + 1, j));
    }
    for (std::size_t j = 0; j < n; j++)
    {
      Q(i, j) = narrowed(wide(Q(i, j)) + wide(s1) * Q(row_start, j) + wide(s2) * Q(row_start + 1, j));
    }
  }

  return std::make_tuple(Q, C, A);
}

std::pair<std::vector<int>, std::vector<int>> RingMatrix::Conditioning(RingMatrix A, std::size_t col_1,
                                                                       std::size_t col_2, std::size_t row_start)
{
  std::size_t k = A._rows - row_start - 2;
  int d11 = A(row_start, col_1);
  int d12 = A(row_start, col_2);
  int d21 = A(row_start + 1, col_1);
  int d22 = A(row_start + 1, col_2);
  std::vector<int> ci = std::vector<int>(k, 0);  //[Int](repeating: 0, count : k)
  if (static_cast<std::int64_t>(d11) * d22 == static_cast<std::int64_t>(d12) * d21)
  {
    for (std::size_t s = (row_start + 2); s < A._rows; s++)
    {
      if (static_cast<std::int64_t>(d11) * A(s, col_2) != static_cast<std::int64_t>(d12) * A(s, col_1))
      {
        ci[s - row_start - 2] = 1;
        d21 = narrowed(wide(d21) + A(s, col_1));
        d22 = narrowed(wide(d22) + A(s, col_2));
        break;
      }
    }
  }

  // We now have  det( d11 & d12 \\ d21 & d22 ) \neq 0.
  if (d11 > 1)
  {
    // Perform a modified Algorithm 6.15:
    std::vector<int> F = {d11};
    int ahat = d21;
    std::size_t i = 0;
    bool has_gi = false;
    bool neg = false;

    int biprime = 0;
    int ahatprime = 0;
    int bi = 0;
    int bip = 0;
    while (i < k)
    {
      if (!has_gi)
      {
        bi = A(row_start + 2 + i, col_1);
        bip = A(row_start + 2 + i, col_2);
        int gi = Ring::greatestCommonDivisor(ahat, bi);
        if (gi == 0)
        {
          i += 1;
          continue;
        }
        ahatprime = Ring::modulo(ahat / gi, d11);
        biprime = Ring::modulo(bi / gi, d11);
        neg = false;
        if (sign(static_cast<std::int64_t>(d11) * d22 - static_cast<std::int64_t>(d12) * d21) !=
            sign(static_cast<std::int64_t>(d11) * bip - static_cast<std::int64_t>(d12) * bi))
        {
          biprime = -biprime;
          neg = true;
        }
        has_gi = true;
      }

      std::variant<std::vector<int>, int> res = Algorithm_6_14(ahatprime, biprime, d11, F);

      if (res.index() == 0)
      {
        F = std::get<0>(res);
        std::sort(F.begin(), F.end());
        F = RemovedDuplicates(F);
      }
      else
      {
        int convertedRes = std::get<1>(res);
        if (neg)
        {
          ci[i] -= convertedRes;
          d21 = narrowed(wide(d21) - wide(convertedRes) * bi);
          d22 = narrowed(wide(d22) - wide(convertedRes) * bip);
          ahat = Ring::modulo(narrowed(wide(ahat) - wide(convertedRes) * bi), d11);
        }
        else
        {
          ci[i] += convertedRes;
          d21 = narrowed(wide(d21) + wide(convertedRes) * bi);
          d22 = narrowed(wide(d22) + wide(convertedRes) * bip);
          ahat = Ring::modulo(narrowed(wide(ahat) + wide(convertedRes) * bi), d11);
        }
        has_gi = false;
        i += 1;
      }
    }
  }

  return std::make_pair(std::vector<int>{d21, d22}, ci);
}

const int RingMatrix::HNF_C_Iwaniec = 3;

std::variant<std::vector<int>, int> RingMatrix::Algorithm_6_14(int a, int b, int N, std::vector<int> Nfact)
{
  std::size_t k = 0;
  int HNF_C_IwaniecLocal = RingMatrix::HNF_C_Iwaniec;

  if (N <= 1)
  {
    // every c works modulo 1: the int alternative (a braced empty return would be the vector alternative, an
    // empty factorization that the caller adopts, after which no column is ever found)
    return int{0};
  }

  while (true)
  {
    if (N == 2)
    {
      k = 1;
    }
    else
    {
      double temp = std::log(double(N)) / std::log(2.0);
      k = static_cast<std::size_t>(static_cast<double>(HNF_C_IwaniecLocal) * temp * (std::pow(std::log(temp), 2)));
    }

    // Prepare B
    std::vector<bool> B = std::vector<bool>(k + 1, true);  //   [Bool](repeating: true, count: k+1)

    // Compute residues
    std::size_t t = Nfact.size();
    std::vector<int> ai = std::vector<int>(t, 0);  // [Int](repeating: 0, count: t)
    std::vector<int> bi = std::vector<int>(t, 0);  // [Int](repeating: 0, count: t)

    for (std::size_t i = 0; i < t; i++)
    {
      ai[i] = Ring::modulo(a, Nfact[i]);
      bi[i] = Ring::modulo(b, Nfact[i]);
    }

    // Compute extended GCDs
    std::vector<int> xi = std::vector<int>(t, 0);  //[Int](repeating: 0, count: t)
    for (std::size_t i = 0; i < t; i++)
    {
      // (gi: Int, xi: Int, yi: Int)
      std::tuple<int, int, int> extendedGCD = Ring::extendedGreatestCommonDivisor(bi[i], Nfact[i]);
      xi[i] = std::get<1>(extendedGCD);
      if ((1 < std::get<0>(extendedGCD)) && (std::get<0>(extendedGCD) < Nfact[i]))
      {
        std::vector<int> res{};
        for (std::size_t l = 0; l < i; l++) res.push_back(Nfact[l]);
        res.push_back(std::get<0>(extendedGCD));
        res.push_back(Nfact[i] / std::get<0>(extendedGCD));
        for (std::size_t l = i + 1; l < t; l++) res.push_back(Nfact[l]);
        return res;
      }
    }

    // Do sieving
    for (std::size_t i = 0; i < t; i++)
    {
      if (bi[i] != 0)
      {
        int si = Ring::modulo(narrowed((-wide(ai[i]) * xi[i]) % Nfact[i]), Nfact[i]);
        std::size_t idx = static_cast<std::size_t>(si);
        while (idx <= k)
        {
          B[idx] = false;
          idx += static_cast<std::size_t>(Nfact[i]);
        }
      }
    }
    // Find result

    for (std::size_t c = 0; c < (k + 1); c++)
    {
      if (B[c] == true)
      {
        for (std::size_t i = 0; i < t; i++)
        {
          int gi = Ring::greatestCommonDivisor(
              narrowed((wide(ai[i]) + static_cast<std::int64_t>(c) * bi[i]) % Nfact[i]), Nfact[i]);

          if (gi > 1)
          {
            std::vector<int> res{};
            for (std::size_t l = 0; l < i; l++) res.push_back(Nfact[l]);
            res.push_back(gi);
            res.push_back(Nfact[i] / gi);
            for (std::size_t l = (i + 1); l < t; l++) res.push_back(Nfact[l]);

            return res;
          }
        }
        return int(c);
      }
    }
    HNF_C_IwaniecLocal *= 2;
  }
  // qDebug() << "Should not get here";
  // assert(false);
}

std::vector<int> RingMatrix::RemovedDuplicates(std::vector<int> array)
{
  std::vector<int> res{};

  if (array.size() > 0)
  {
    res.push_back(array[0]);
    for (std::size_t i = 1; i < array.size(); i++)
    {
      if (array[i] != res[res.size() - 1])
      {
        res.push_back(array[i]);
      }
    }
  }
  return res;
}

// Smith Normal Form
// ====================================================================================

std::tuple<RingMatrix, RingMatrix, RingMatrix> RingMatrix::SmithNormalForm()
{
  std::size_t n = this->_rows;
  std::size_t m = this->_columns;

  // (U: RingMatrix, A: RingMatrix, rp: [Int])
  std::tuple<RingMatrix, RingMatrix, std::vector<std::size_t>> hnf = HermiteNormalForm();

  RingMatrix U = std::get<0>(hnf);
  RingMatrix A = std::get<1>(hnf);
  std::vector rp = std::get<2>(hnf);
  std::size_t r = rp.size();

  RingMatrix V = RingMatrix::identity(m);

  // Transform A via V so that the left r x r block of A is invertible
  for (std::size_t i = 0; i < r; i++)
  {
    if (rp[i] > i)
    {
      A.swapColumns(i, rp[i]);
      V.swapColumns(i, rp[i]);
    }
  }

  // Phase one
  for (std::size_t i = 0; i < r; i++)
  {
    Smith_Theorem5(A, U, V, i);
  }

  std::size_t beg = 0;
  while (beg < r && A(beg, beg) == 1)
  {
    beg += 1;
  }

  // Phase two
  if (beg < r && r < m)
  {
    for (std::size_t i = beg; i < r; i++)
    {
      Smith_Theorem8(A, U, V, i, r);
    }

    // Run transposed Phase One
    RingMatrix AA = A.submatrix(beg, beg, r - beg, r - beg).transposed();
    RingMatrix UU = RingMatrix::identity(r - beg);
    RingMatrix VV = RingMatrix::identity(r - beg);
    // Check if it is actually not a diagonal matrix
    for (std::size_t i = 0; i < (r - beg); i++)
    {
      Smith_Theorem5(AA, UU, VV, i);
    }

    // Insert AA (transposed back)
    A.assignSubmatrix(beg, beg, AA.transposed());

    // Insert transformations
    RingMatrix temp = UU;
    UU = VV.transposed();
    VV = temp.transposed();

    U.assignSubmatrix(beg, 0, UU * U.submatrix(beg, 0, r - beg, n));
    V.assignSubmatrix(0, beg, V.submatrix(0, beg, m, r - beg) * VV);
  }

  // V.denominator = self.denominator
  return std::make_tuple(U, V, A);
}

void RingMatrix::Smith_Theorem5(RingMatrix& A, RingMatrix& U, RingMatrix& V, std::size_t col)
{
  std::size_t n = A._rows;
  std::size_t m = A._columns;

  // Lemma 6:
  for (std::size_t i = col; i-- > 0;)  // note: starts at col-1
  {
    // Compute ci[0] such that GCD(A[i, col] + ci[0] * A[i + 1, col], A[i, i])
    // equals GCD(A[i, col], A[i + 1, col], A[i, i])
    std::vector<int> ci = Algorithm_6_15(A(i, col), {A(i + 1, col)}, A(i, i));

    // Add ci[0] times the (i+1)-th row to the i-th row
    for (std::size_t j = 0; j < m; j++)
    {
      A(i, j) = narrowed(wide(A(i, j)) + wide(ci[0]) * A(i + 1, j));
    }
    for (std::size_t j = 0; j < n; j++)
    {
      U(i, j) = narrowed(wide(U(i, j)) + wide(ci[0]) * U(i + 1, j));
    }

    // Reduce i-th row modulo A[i, i]
    for (std::size_t j = (i + 1); j < m; j++)
    {
      std::pair<int, int> divmod = Ring::divisionModulo(A(i, j), A(i, i));
      if (divmod.first != 0)
      {
        // Subtract d times the i-th column from the j-th column
        A(i, j) = divmod.second;
        for (std::size_t k = 0; k < m; k++)
        {
          V(k, j) = narrowed(wide(V(k, j)) - wide(divmod.first) * V(k, i));
        }
      }
    }
  }

  // Lemma 7
  for (std::size_t j = 0; j < col; j++)
  {
    // Apply lemma 7 to submatrix starting at (j, j)
    std::tuple<int, int, int> extendedGCD = Ring::extendedGreatestCommonDivisor(A(j, j), A(j, col));
    const std::int64_t ss = -wide(A(j, col)) / std::get<0>(extendedGCD);
    int tt = A(j, j) / std::get<0>(extendedGCD);
    // Transform columns j and col by a 2x2 matrix
    A(j, j) = std::get<0>(extendedGCD);
    A(j, col) = 0;
    for (std::size_t i = (j + 1); i < n; i++)
    {
      int temp = A(i, j);
      A(i, j) = narrowed(wide(std::get<1>(extendedGCD)) * A(i, j) + wide(std::get<2>(extendedGCD)) * A(i, col));
      A(i, col) = narrowed(wide(ss) * temp + wide(tt) * A(i, col));
    }
    for (std::size_t i = 0; i < m; i++)
    {
      int temp = V(i, j);
      V(i, j) = narrowed(wide(std::get<1>(extendedGCD)) * V(i, j) + wide(std::get<2>(extendedGCD)) * V(i, col));
      V(i, col) = narrowed(wide(ss) * temp + wide(tt) * V(i, col));
    }

    // Clear column j in rows below
    for (std::size_t i = (j + 1); i < n; i++)
    {
      int mul = A(i, j) / A(j, j);
      if (mul != 0)
      {
        for (std::size_t jj = 0; jj < m; jj++)
        {
          A(i, jj) = narrowed(wide(A(i, jj)) - wide(mul) * A(j, jj));
        }
        for (std::size_t jj = 0; jj < n; jj++)
        {
          U(i, jj) = narrowed(wide(U(i, jj)) - wide(mul) * U(j, jj));
        }
      }
    }

    // Reduce j-th row modulo A[j, j]
    for (std::size_t jj = (j + 1); jj < m; jj++)
    {
      std::pair<int, int> divmod = Ring::divisionModulo(A(j, jj), A(j, j));
      if (divmod.first != 0)
      {
        // Subtract d times the i-th column from the j-th column
        A(j, jj) = divmod.second;
        for (std::size_t k = 0; k < m; k++)
        {
          V(k, jj) = narrowed(wide(V(k, jj)) - wide(divmod.first) * V(k, j));
        }
      }
    }
  }

  // Make A[col, col] positive
  if (A(col, col) < 0)
  {
    for (std::size_t jj = col; jj < m; jj++)
    {
      A(col, jj) = -A(col, jj);
    }
    for (std::size_t jj = 0; jj < n; jj++)
    {
      U(col, jj) = -U(col, jj);
    }
  }

  // Reduce col-th row modulo A[col, col]
  for (std::size_t j = (col + 1); j < m; j++)
  {
    std::pair<int, int> divmod = Ring::divisionModulo(A(col, j), A(col, col));
    if (divmod.first != 0)
    {
      // Subtract d times the col-th column from the j-th column
      A(col, j) = divmod.second;
      for (std::size_t k = 0; k < m; k++)
      {
        V(k, j) = narrowed(wide(V(k, j)) - wide(divmod.first) * V(k, col));
      }
    }
  }
}

void RingMatrix::Smith_Theorem8(RingMatrix& A, RingMatrix& U, RingMatrix& V, std::size_t row, std::size_t r)
{
  std::size_t n = A._rows;
  std::size_t m = A._columns;

  for (std::size_t j = r; j < m; j++)
  {
    if (A(row, j) != 0)
    {
      std::tuple<int, int, int> extendedGCD = Ring::extendedGreatestCommonDivisor(A(row, row), A(row, j));
      const std::int64_t ss = -wide(A(row, j)) / std::get<0>(extendedGCD);
      int tt = A(row, row) / std::get<0>(extendedGCD);
      // Transform columns row and j by a 2x2 matrix
      A(row, row) = std::get<0>(extendedGCD);
      A(row, j) = 0;

      for (std::size_t i = (row + 1); i < n; i++)
      {
        int temp = A(i, row);
        A(i, row) = narrowed(wide(std::get<1>(extendedGCD)) * A(i, row) + wide(std::get<2>(extendedGCD)) * A(i, j));
        A(i, j) = narrowed(wide(ss) * temp + wide(tt) * A(i, j));
      }
      for (std::size_t i = 0; i < m; i++)
      {
        int temp = V(i, row);
        V(i, row) = narrowed(wide(std::get<1>(extendedGCD)) * V(i, row) + wide(std::get<2>(extendedGCD)) * V(i, j));
        V(i, j) = narrowed(wide(ss) * temp + wide(tt) * V(i, j));
      }

      // Reduce column row
      for (std::size_t i = (row + 1); i < n; i++)
      {
        int d = Ring::floorDivision(A(i, row), A(row, row));
        if (d != 0)
        {
          for (std::size_t jj = 0; jj < m; jj++)
          {
            A(i, jj) = narrowed(wide(A(i, jj)) - wide(d) * A(row, jj));
          }
          for (std::size_t jj = 0; jj < n; jj++)
          {
            U(i, jj) = narrowed(wide(U(i, jj)) - wide(d) * U(row, jj));
          }
        }
      }
    }
  }
}

std::vector<int> RingMatrix::Algorithm_6_15(int a, std::vector<int> bi, int N)
{
  // the gcd with N depends on |N| only; modulo 0 or 1 every ci works, and the remainders below need N > 1
  N = std::abs(N);
  if (N <= 1)
  {
    return std::vector<int>(bi.size(), 0);
  }
  std::vector<int> F = {N};
  int ahat = a;
  std::size_t i = 0;
  std::size_t n = bi.size();
  bool has_gi = false;
  std::vector<int> ci(n, 0);

  int ahatprime = 0;
  int biprime = 0;

  while (i < n)
  {
    if (!has_gi)
    {
      int gi = Ring::greatestCommonDivisor(ahat, bi[i]);
      if (gi == 0)
      {
        // both ahat and bi[i] are zero: take 0 as ci[i] and continue with next entry
        ci[i] = 0;
        i += 1;
        continue;
      }
      ahatprime = (ahat / gi) % N;
      biprime = (bi[i] / gi) % N;
      has_gi = true;
    }
    std::variant<std::vector<int>, int> res = Algorithm_6_14(ahatprime, biprime, N, F);

    if (res.index() == 0)
    {
      F = std::get<0>(res);
      std::sort(F.begin(), F.end());
      F = RemovedDuplicates(F);
    }
    else
    {
      int convertedRes = std::get<1>(res);
      ci[i] = convertedRes;
      // widened as everywhere else: the product of two residues overflows 32 bits for N > 46340
      ahat = narrowed((wide(ahat) + wide(convertedRes) * wide(bi[i])) % N);
      i += 1;
      has_gi = false;
    }
  }
  return ci;
}
