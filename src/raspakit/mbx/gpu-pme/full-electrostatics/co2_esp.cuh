#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace co2_esp {
// Ewald splitting with prolates, Liang et al., Nat. Commun. 17, 6681 (2026).
// https://doi.org/10.1038/s41467-026-73232-8, Eqs. 3-6, 9, 13-15.
// The Horner series use y = x*x for the lowest even prolate spheroidal wave
// function psi_c(x), normalized at x=0. Diagonalize -((1-x*x) psi')' +
// c*c*x*x*psi in the first 60 normalized Legendre modes (even subspace).
// Project through degree 40, convert to powers of y and round to 17 digits.
// Integrals and derivatives below are analytic operations on that polynomial.
constexpr double splitC=12.024, windowC=14.5, pi=3.14159265358979323846;
constexpr double windowIntegral=0.32913641724602311, chargeSelf=2.7667157695475186, dipoleSelf=10.381142339946054;
__host__ __device__ inline double splitShape(double y) {
    double value = 1.966970244101607e-10;
    value = value*y + (-4.2553950911284012e-09);
    value = value*y + (5.5226434315598547e-08);
    value = value*y + (-5.7498933146414838e-07);
    value = value*y + (5.2287218510061217e-06);
    value = value*y + (-4.2335144688027686e-05);
    value = value*y + (0.00030500504825452875);
    value = value*y + (-0.0019441263218324607);
    value = value*y + (0.010883403573317893);
    value = value*y + (-0.053059911594874269);
    value = value*y + (0.22312528155533243);
    value = value*y + (-0.80036960575746141);
    value = value*y + (2.4174364414915095);
    value = value*y + (-6.0538439743695713);
    value = value*y + (12.334965827891414);
    value = value*y + (-19.970082953017215);
    value = value*y + (24.901213336255793);
    value = value*y + (-22.89371757879691);
    value = value*y + (14.513428893813062);
    value = value*y + (-5.6282302943123614);
    value = value*y + (1);
    return value;
}
__host__ __device__ inline double windowShape(double y) {
    double value = 5.123736817339836e-08;
    value = value*y + (-9.2747161240623187e-07);
    value = value*y + (9.4127101335309608e-06);
    value = value*y + (-7.2794786305056407e-05);
    value = value*y + (0.00047914886959227361);
    value = value*y + (-0.0027868782132321286);
    value = value*y + (0.014432045969632502);
    value = value*y + (-0.066349507625452608);
    value = value*y + (0.26910778743719183);
    value = value*y + (-0.95551591316189455);
    value = value*y + (2.9437077208621067);
    value = value*y + (-7.7877371185994333);
    value = value*y + (17.479402924814469);
    value = value*y + (-32.805479039274381);
    value = value*y + (50.575973953484592);
    value = value*y + (-62.619494744171107);
    value = value*y + (60.423522013069189);
    value = value*y + (-43.549507849871986);
    value = value*y + (21.948205417620901);
    value = value*y + (-6.8678890176423479);
    value = value*y + (0.99999999999999989);
    return value;
}
__host__ __device__ inline double windowPrimeOverX(double y) {
    double value = 2.0494947269359343e-06;
    value = value*y + (-3.5243921271436811e-05);
    value = value*y + (0.00033885756480711457);
    value = value*y + (-0.0024750227343719178);
    value = value*y + (0.015332763826952756);
    value = value*y + (-0.083606346396963863);
    value = value*y + (0.40409728714971005);
    value = value*y + (-1.7250871982617677);
    value = value*y + (6.4585868984926034);
    value = value*y + (-21.021350089561679);
    value = value*y + (58.874154417242138);
    value = value*y + (-140.17926813478979);
    value = value*y + (279.6704467970315);
    value = value*y + (-459.27670654984132);
    value = value*y + (606.91168744181505);
    value = value*y + (-626.19494744171107);
    value = value*y + (483.38817610455351);
    value = value*y + (-261.29704709923192);
    value = value*y + (87.792821670483605);
    value = value*y + (-13.735778035284696);
    return value;
}
__host__ __device__ inline double splitIntegralOverX(double y) {
    double value = 1.3273286811186948e-11;
    value = value*y + (-3.018838129302576e-10);
    value = value*y + (4.1296174788336948e-09);
    value = value*y + (-4.5452344305241272e-08);
    value = value*y + (4.3837536968958569e-07);
    value = value*y + (-3.7783649165949054e-06);
    value = value*y + (2.909869919991057e-05);
    value = value*y + (-0.00019921647972615862);
    value = value*y + (0.0012044513717059371);
    value = value*y + (-0.0063826823539276465);
    value = value*y + (0.029396392145898492);
    value = value*y + (-0.11654711630082625);
    value = value*y + (0.39343291320902329);
    value = value*y + (-1.1166177060179012);
    value = value*y + (2.6251803440659183);
    value = value*y + (-5.0228675841168009);
    value = value*y + (7.6549532909206528);
    value = value*y + (-9.0486299212606642);
    value = value*y + (8.0309065181438406);
    value = value*y + (-5.190571169973027);
    value = value*y + (2.7667157695475186);
    return value;
}
__host__ __device__ inline double splitPrimeOverX(double y) {
    double value = 2.1768190370346592e-08;
    value = value*y + (-4.4739181076264182e-07);
    value = value*y + (5.500650481806482e-06);
    value = value*y + (-5.4088289723237115e-05);
    value = value*y + (0.00046292439039220248);
    value = value*y + (-0.0035138793724332614);
    value = value*y + (0.023628143750327384);
    value = value*y + (-0.13984996876776334);
    value = value*y + (0.72267082302356223);
    value = value*y + (-3.2296372710873893);
    value = value*y + (12.346484701277367);
    value = value*y + (-39.85911377488258);
    value = value*y + (107.01375239285434);
    value = value*y + (-234.48971826375924);
    value = value*y + (409.52813367428325);
    value = value*y + (-552.51543425284808);
    value = value*y + (551.15663694628699);
    value = value*y + (-380.04245669294789);
    value = value*y + (160.6181303628768);
    value = value*y + (-31.143427019838164);
    return value;
}

struct Radial {
    double potential;
    double h;
    double b2extra;
};

__host__ __device__ inline Radial radial(double r, double cutoff) {
    const double x = r / cutoff;
    const double y = x * x;
    // L = (1-I)/r. The field uses b1 = (L+h)/r^2 and the tensor uses
    // b2 = (3*b1+b2extra)/r^2. Self contributions are treated separately.
    return {(1 - x * splitIntegralOverX(y)) / r, chargeSelf * splitShape(y) / cutoff,
            -splitPrimeOverX(y) / (cutoff * cutoff * cutoff)};
}

// At close contact the bare Coulomb and Thole-damped singular terms cancel.
// With S(r)=A((r/rc)^2)/rc the finite complements of 1/r^3 and 3/r^5
// are 2 A'/rc^3 and -4 A''/rc^5, respectively.
struct DampedContact {
    double potential, field, isotropic, radial;
};

__host__ __device__ inline double decayRatio(double u) {
    return u == 0.0 ? 1.0 : -expm1(-u) / u;
}

__host__ __device__ inline DampedContact dampedContact(double r, double cutoff, double inverseWidth2,
                                                       double chargeDamping, double dipoleDamping) {
    const double x = r / cutoff;
    const double y = x * x;
    // First and second derivatives of splitIntegralOverX, restricted to y < 1e-6.
    // The neglected terms are below 3e-23 and 2e-22, respectively.
    constexpr double a1 = -5.190571169973027, a2 = 8.0309065181438406, a3 = -9.0486299212606642;
    constexpr double a4 = 7.6549532909206528, a5 = -5.0228675841168009;
    const double first = ((4*a4*y + 3*a3)*y + 2*a2)*y + a1;
    const double second = ((20*a5*y + 12*a4)*y + 6*a3)*y + 2*a2;
    const double cutoff3 = cutoff * cutoff * cutoff;
    const double finiteB1 = 2 * first / cutoff3;
    const double finiteB2 = -4 * second / (cutoff3 * cutoff * cutoff);

    const double r2 = r * r;
    const double chargeScale = chargeDamping * inverseWidth2 * inverseWidth2;
    const double dipoleScale = dipoleDamping * inverseWidth2 * inverseWidth2;
    const double chargeFactor = chargeScale * r * decayRatio(chargeScale * r2 * r2);
    const double u = dipoleScale * r2 * r2;
    const double dipoleDecay = decayRatio(u);
    return {chargeFactor * r2 - splitIntegralOverX(y) / cutoff,
            chargeFactor + finiteB1,
            dipoleScale * r * dipoleDecay + finiteB1,
            (dipoleScale / r) * (3 * dipoleDecay - 4 * exp(-u)) + finiteB2};
}

inline int meshDimension(double edge, double cutoff) {
    // Circumscribe the Fourier support and round up to a 2/3/5-smooth FFT size.
    constexpr double oversampling = 1.8;
    const double needed = std::ceil(oversampling * splitC * edge / (pi * cutoff));
    if (!(needed >= 0 && needed < 10000)) throw std::runtime_error("ESP mesh size out of range");
    for (int dimension = std::max(8, static_cast<int>(needed)); ; ++dimension) {
        int remainder = dimension;
        for (int factor : {2, 3, 5}) {
            while (remainder % factor == 0) remainder /= factor;
        }
        if (remainder == 1) return dimension;
    }
}

inline std::vector<double> influence(const int* dims, const double* inverseCell, double volume, double cutoff) {
    const int nx = dims[0], ny = dims[1], nz = dims[2];
    const int half = nx / 2 + 1;
    std::vector<double> weights(static_cast<std::size_t>(half) * ny * nz, 0.0);

    // For |z| <= c, the finite Fourier transform is F(0) psi(z/c)/psi(0).
    // Six-point spreading uses phi(u) = psi(u/3), with F(0) = 6 integral_0^1 psi(t) dt.
    auto windowTransform = [](int mode, int dimension) {
        const double z = 6 * pi * mode / (dimension * windowC);
        return 6 * windowIntegral * windowShape(z * z);
    };
    for (int y = 0; y < ny; ++y) {
        const int my = y > ny / 2 ? y - ny : y;
        for (int x = 0; x < half; ++x) {
            for (int z = 0; z < nz; ++z) {
                const int mz = z > nz / 2 ? z - nz : z;
                double k2 = 0;
                for (int d = 0; d < 3; ++d) {
                    const double kd = 2 * pi * (inverseCell[3*d] * x + inverseCell[3*d+1] * my +
                                                inverseCell[3*d+2] * mz);
                    k2 += kd * kd;
                }
                const double u2 = k2 * cutoff * cutoff / (splitC * splitC);
                if (k2 == 0 || u2 > 1) continue;
                const double width = windowTransform(x, nx) * windowTransform(my, ny) * windowTransform(mz, nz);
                // The native reciprocal influence is indexed [y][x half-spectrum][z].
                const auto index = (static_cast<std::size_t>(y) * half + x) * nz + z;
                weights[index] = 4 * pi * splitShape(u2) / (volume * k2 * width * width);
            }
        }
    }
    return weights;
}
}  // namespace co2_esp
