#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace water_esp {
// Ewald splitting with prolates, Liang et al., Nat. Commun. 17, 6681 (2026).
// https://doi.org/10.1038/s41467-026-73232-8, Eqs. 3-6, 9, 13-15.
// The Horner series use y = x*x for the lowest even prolate spheroidal wave
// function psi_c(x), normalized at x=0. Diagonalize -((1-x*x) psi')' +
// c*c*x*x*psi in the first 60 normalized Legendre modes (even subspace).
// Project through degree 40, convert to powers of y and round to 17 digits.
// Integrals and derivatives below are analytic operations on that polynomial.
// This preset is tied to the WaterESP capability and checkpoint format 26.
// The fixed 20-point mesh is validated for the W512 box with a 9 A cutoff.
constexpr int meshSize=20, windowSize=6;
constexpr double splitC=16.5, windowC=14.5, pi=3.14159265358979323846;
constexpr double windowIntegral=0.32913641724602311, chargeSelf=3.2410224072145057, dipoleSelf=17.002035250348921;
__host__ __device__ inline double splitShape(double y) {
    double value = 1.9493490418006723e-06;
    value = value*y + (-3.183426878579357e-05);
    value = value*y + (0.00027981311159464646);
    value = value*y + (-0.0018052576353036543);
    value = value*y + (0.009669954597177545);
    value = value*y + (-0.045268127284809841);
    value = value*y + (0.18824758782591364);
    value = value*y + (-0.69610480520863527);
    value = value*y + (2.2780078672794595);
    value = value*y + (-6.5509990979393908);
    value = value*y + (16.415814354420057);
    value = value*y + (-35.492633330560302);
    value = value*y + (65.44691378572584);
    value = value*y + (-101.49614606426046);
    value = value*y + (130.11621058419382);
    value = value*y + (-134.88596099515834);
    value = value*y + (109.78881997095098);
    value = value*y + (-67.279017472207471);
    value = value*y + (29.072831629943099);
    value = value*y + (-7.868829545501959);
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
    double value = 1.5409472985263671e-07;
    value = value*y + (-2.6455276526165712e-06);
    value = value*y + (2.4510285527315195e-05);
    value = value*y + (-0.00016716801276612045);
    value = value*y + (0.00094971331897573767);
    value = value*y + (-0.0047327424149260326);
    value = value*y + (0.021038436215443681);
    value = value*y + (-0.083558935979662061);
    value = value*y + (0.29532298166654625);
    value = value*y + (-0.92312760287232953);
    value = value*y + (2.5335248645404254);
    value = value*y + (-6.0543378902839127);
    value = value*y + (12.477347886033728);
    value = value*y + (-21.930085576012299);
    value = value*y + (32.439196465016416);
    value = value*y + (-39.742583818542727);
    value = value*y + (39.536447287499058);
    value = value*y + (-31.150400451828663);
    value = value*y + (18.845139750764041);
    value = value*y + (-8.5010176251744607);
    value = value*y + (3.2410224072145057);
    return value;
}
__host__ __device__ inline double splitPrimeOverX(double y) {
    double value = 0.00025271535695832421;
    value = value*y + (-0.0039206719811777585);
    value = value*y + (0.032647700322383837);
    value = value*y + (-0.19892993519168334);
    value = value*y + (1.0028972648383789);
    value = value*y + (-4.4014504458812107);
    value = value*y + (17.083210206940269);
    value = value*y + (-58.658373057722763);
    value = value*y + (177.19378899992773);
    value = value*y + (-467.10256705339873);
    value = value*y + (1064.0804431069787);
    value = value*y + (-2070.583558477098);
    value = value*y + (3393.838625001174);
    value = value*y + (-4605.3179709625829);
    value = value*y + (5060.5146485425603);
    value = value*y + (-4371.6842200397004);
    value = value*y + (2846.6242046999323);
    value = value*y + (-1308.3168189768039);
    value = value*y + (376.90279501528079);
    value = value*y + (-51.006105751046768);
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
    // These coefficients are the first terms of the water-specific integral.
    constexpr double a1=-8.5010176251744607, a2=18.845139750764041, a3=-31.150400451828663, a4=39.536447287499058, a5=-39.742583818542727;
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

inline std::vector<double> influence(const int* dims, const double* inverseCell, double volume, double cutoff) {
    const int nx = dims[0], ny = dims[1], nz = dims[2];
    const int half = nx / 2 + 1;
    std::vector<double> weights(static_cast<std::size_t>(half) * ny * nz, 0.0);

    // For |z| <= c, the finite Fourier transform is F(0) psi(z/c)/psi(0).
    // P-point window, F(0) = P integral_0^1 psi(t) dt.
    auto windowTransform = [](int mode, int dimension) {
        const double z = windowSize * pi * mode / (dimension * windowC);
        return windowSize * windowIntegral * windowShape(z * z);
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
}  // namespace water_esp
