module;

export module double3;

import std;

import int3;
import bool3;
import hashcombine;
import archive;
import json;

export union double3
{
  //    #ifdef __AVX__
  //      __m256d vec;
  //    #endif
  double v[4];
  /// The archive form of this type is its memory image: containers of it are streamed in bulk.
  static constexpr bool archiveIsMemoryImage = true;
  struct
  {
    double x, y, z, w;
  };

  //    #ifdef __AVX__
  //      double3(__m256d const& v): vec(v) {}
  //      double3& operator = (__m256d const& x) { vec = x; return *this; }
  //    #endif
  double3() : x(0.0), y(0.0), z(0.0), w(0.0) {}
  double3(double v) : x(v), y(v), z(v), w(0.0) {}
  double3(double x, double y, double z) : x(x), y(y), z(z), w(0.0) {}
  double3(int3 a) : x(double(a.x)), y(double(a.y)), z(double(a.z)), w(0.0) {}
  double3(double a[3]) : x(double(a[0])), y(double(a[1])), z(double(a[2])), w(0.0) {}

  bool operator==(double3 const& rhs) const { return (x == rhs.x) && (y == rhs.y) && (z == rhs.z); }

  inline double& operator[](std::size_t i) { return v[i]; }
  inline const double& operator[](std::size_t i) const { return v[i]; }

  double3 normalized() const;
  double3 fract() const;

  inline double length() { return std::sqrt(x * x + y * y + z * z); }
  inline double length_squared() const { return (x * x + y * y + z * z); }
  inline double length() const { return std::sqrt(x * x + y * y + z * z); }
  inline static double3 abs(double3 v1) { return double3(std::abs(v1.x), std::abs(v1.y), std::abs(v1.z)); }
  inline static double3 rint(double3 const& v) { return double3(std::rint(v.x), std::rint(v.y), std::rint(v.z)); }
  // v - floor(v) rounds to 1.0 for tiny negative components (e.g. -5e-17); map that to 0.0 to stay in [0, 1)
  inline static double3 fract(double3 const& v)
  {
    double3 s(v.x - std::floor(v.x), v.y - std::floor(v.y), v.z - std::floor(v.z));
    if (s.x >= 1.0) s.x = 0.0;
    if (s.y >= 1.0) s.y = 0.0;
    if (s.z >= 1.0) s.z = 0.0;
    return s;
  }
  inline static double dot(const double3& v1, const double3& v2)
  {
    // #ifdef __AVX__
    //         __m256d dp = _mm256_mul_pd(v1.vec, v2.vec);
    //         __m128d a = _mm256_extractf128_pd(dp, 0);
    //         __m128d b = _mm256_extractf128_pd(dp, 1);
    //         __m128d c = _mm_add_pd(a, b);
    //         __m128d yy = _mm_unpackhi_pd(c, c);
    //         __m128d dotproduct = _mm_add_pd(c, yy);
    //         return _mm_cvtsd_f64(dotproduct);
    // #else
    return v1.x * v2.x + v1.y * v2.y + v1.z * v2.z;
    // #endif
  }
  inline static double3 max(const double3& v1, const double3& v2)
  {
    return double3(std::max(v1.x, v2.x), std::max(v1.y, v2.y), std::max(v1.z, v2.z));
  }
  inline static double3 min(const double3& v1, const double3& v2)
  {
    return double3(std::min(v1.x, v2.x), std::min(v1.y, v2.y), std::min(v1.z, v2.z));
  }
  inline static double3 cross(const double3& v1, const double3& v2)
  {
    return double3(v1.y * v2.z - v1.z * v2.y, v1.z * v2.x - v1.x * v2.z, v1.x * v2.y - v1.y * v2.x);
  }
  inline static double3 normalize(const double3& v)
  {
    // a zero vector stays zero, as in 'normalized()', instead of becoming NaN
    double length = std::sqrt((v.x * v.x) + (v.y * v.y) + (v.z * v.z));
    if (length == 0.0) return v;
    return double3(v.x / length, v.y / length, v.z / length);
  }
  inline static double3 flip(double3 v, bool3 flip, double3 boundary)
  {
    return double3(flip.x ? boundary.x - v.x : v.x, flip.y ? boundary.y - v.y : v.y, flip.z ? boundary.z - v.z : v.z);
  }
  inline void clamp(double3 low, double3 high)
  {
    x = std::clamp(x, low.x, high.x);
    y = std::clamp(y, low.y, high.y);
    z = std::clamp(z, low.z, high.z);
  }
  inline void clamp(double low, double high)
  {
    x = std::clamp(x, low, high);
    y = std::clamp(y, low, high);
    z = std::clamp(z, low, high);
  }

  inline static bool is_perpendicular(double3 u, double3 v, double precision = 1e-10)
  {
    return std::fabs(double3::dot(u, v)) < precision;
  }

  inline static double3 perpendicular(double3 u, double3 v)
  {
    // normalize first, so that the collinearity test does not depend on the lengths of 'u' and 'v'
    double length_u = u.length();
    double length_v = v.length();
    if (length_u > 0.0) u /= length_u;
    if (length_v > 0.0) v /= length_v;

    double3 w = double3::cross(u, v);
    double length_w = w.length();
    if (length_w >= 1e-10)
    {
      w /= length_w;
      return w;
    }

    // u and v are parallel, or one of them is zero and imposes no constraint: take a vector perpendicular to
    // the nonzero one, and any unit vector when both are zero
    // https://math.stackexchange.com/questions/137362/how-to-find-perpendicular-vector-to-another-vector
    double3 a = length_u > 0.0 ? u : v;
    if (a == double3(0.0, 0.0, 0.0))
    {
      return double3(1.0, 0.0, 0.0);
    }
    w = double3(std::copysign(a.z, a.x), std::copysign(a.z, a.y), -std::copysign(a.x, a.z) - std::copysign(a.y, a.z));
    return w.normalized();
  }

  inline static double angle(double3 v, double3 w)
  {
    return std::atan2(double3::cross(v, w).length(), double3::dot(v, w));
  }

  inline static double angle(double3 posA, double3 posB, double3 posC)
  {
    double3 Rab = posA - posB;
    double3 Rcb = posC - posB;
    return std::atan2(double3::cross(Rab, Rcb).length(), double3::dot(Rab, Rcb));
  }

  inline double3 rotateAroundAxis(const double3& coord, double angle) const
  {
    // the zero axis (coincident points that were to define it) is no rotation, as in 'simd_quatd::fromAxisAngle';
    // the matrix below scaled 'coord' by cos(angle) there
    if (this->x == 0.0 && this->y == 0.0 && this->z == 0.0) return coord;
    double c = std::cos(angle);
    double w = 1.0 - c;
    // Use sin(angle) directly: 'sqrt(1 - c^2)' with a sign flip for negative angles only reproduces
    // sin(angle) on [-pi, pi] and gives the wrong sign for |angle| > pi (e.g. a roll angle in (pi, 2 pi)).
    double s = std::sin(angle);

    // The axis is taken as a direction: the matrix below is a rotation only for a unit vector (an axis of length
    // two stretched the component along it fourfold).
    const double norm = std::sqrt(this->x * this->x + this->y * this->y + this->z * this->z);
    const double ux = this->x / norm, uy = this->y / norm, uz = this->z / norm;

    // Rodrigues' rotation matrix, counter-clockwise by 'angle' looking down the axis (the right-hand rule), as
    // 'simd_quatd::fromAxisAngle' turns. The sine terms had the opposite sign (the transposed matrix, the
    // rotation by -angle).
    double r1 = coord.x * (ux * ux * w + c) + coord.y * (ux * uy * w - uz * s) + coord.z * (ux * uz * w + uy * s);
    double r2 = coord.x * (ux * uy * w + uz * s) + coord.y * (uy * uy * w + c) + coord.z * (uy * uz * w - ux * s);
    double r3 = coord.x * (ux * uz * w - uy * s) + coord.y * (uy * uz * w + ux * s) + coord.z * (uz * uz * w + c);

    return {r1, r2, r3};
  }

  inline double3 operator+(const double3& b) const { return double3(this->x + b.x, this->y + b.y, this->z + b.z); }

  inline double3 operator-(const double3& b) const { return double3(this->x - b.x, this->y - b.y, this->z - b.z); }

  double3 operator-() const { return double3(-this->x, -this->y, -this->z); }
  double3& operator+=(const double3& b)
  {
    this->x += b.x, this->y += b.y, this->z += b.z;
    return *this;
  }
  double3& operator-=(const double3& b)
  {
    this->x -= b.x, this->y -= b.y, this->z -= b.z;
    return *this;
  }
  double3& operator*=(const double& b)
  {
    this->x *= b, this->y *= b, this->z *= b;
    return *this;
  }
  double3& operator/=(const double& b)
  {
    this->x /= b, this->y /= b, this->z /= b;
    return *this;
  }

  friend std::ostream& operator<<(std::ostream& out, const double3& vec);

  struct KeyHash
  {
    std::size_t operator()(const double3& k) const
    {
      // combined in order: the earlier form, h1 ^ (h2 << 1) ^ h3, gave (a, b, c) and (c, b, a) the same hash
      std::size_t seed = 0;
      hash_combine(seed, k.x, k.y, k.z);
      return seed;
    }
  };

  // exact, as 'KeyHash' hashes the exact values; a tolerance cannot be used, since keys that compare equal must
  // have equal hashes
  struct KeyEqual
  {
    bool operator()(const double3& lhs, const double3& rhs) const
    {
      return (lhs.x == rhs.x) && (lhs.y == rhs.y) && (lhs.z == rhs.z);
    }
  };

  // const Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive) const
  //{
  //   archive << x << y << z;
  //   return archive;
  // }

  // Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive)
  //{
  //   archive >> x >> y >> z;
  //   return archive;
  // }

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const double3& vec);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, double3& vec);

  std::string to_string();
  friend void to_json(nlohmann::json&, const double3&);
  friend void from_json(const nlohmann::json&, double3&);

  inline std::string repr() const
  {
    std::ostringstream stream;

    std::print(stream, "[{}, {}, {}]", x, y, z);

    return stream.str();
  }

};

export inline double3 operator*(const double3& a, const double3& b) { return double3(a.x * b.x, a.y * b.y, a.z * b.z); }

export inline double3 operator/(const double3& a, const double3& b) { return double3(a.x / b.x, a.y / b.y, a.z / b.z); }

export inline double3 operator*(const double3& a, double b) { return double3(a.x * b, a.y * b, a.z * b); }

export inline double3 operator*(const double& a, const double3& b) { return double3(a * b.x, a * b.y, a * b.z); }

export inline double3 operator/(const double3& a, double b) { return double3(a.x / b, a.y / b, a.z / b); }

export inline double3 operator/(const double3& a, int3 b) { return double3(a.x / static_cast<double>(b.x), a.y / static_cast<double>(b.y), a.z / static_cast<double>(b.z)); }

export inline double3 sqrt(const double3& a) { return double3(std::sqrt(a.x), std::sqrt(a.y), std::sqrt(a.z)); }

export double3 clamp(double3 value, double3 low, double3 high)
{
  return double3(std::clamp(value.x, low.x, high.x), std::clamp(value.y, low.y, high.y),
                 std::clamp(value.z, low.z, high.z));
}

template <>
struct std::formatter<double3> : std::formatter<std::string_view>
{
  auto format(const double3& v, std::format_context& ctx) const
  {
    std::string temp{};
    std::format_to(std::back_inserter(temp), "({}, {}, {})", v.x, v.y, v.z);
    return std::formatter<std::string_view>::format(temp, ctx);
  }
};

export void to_json(nlohmann::json& j, const double3& a) { j = nlohmann::json{a.x, a.y, a.z}; }

export void from_json(const nlohmann::json& j, double3& a)
{
  std::array<double, 3> data;
  j.get_to(data);
  a = double3(data[0], data[1], data[2]);
}
