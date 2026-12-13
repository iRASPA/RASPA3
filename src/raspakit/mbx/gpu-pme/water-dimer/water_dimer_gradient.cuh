// Called with the two native close images, O,H,H followed by O,H,H, in angstroms.
// Quantities returned per dimer: E, 18 positive Cartesian derivatives, and the 3x3 native virial.
__device__ inline void distribute_lone_pair_gradients(const double* ohh, const double* g1, const double* g2,
                                                       double* gradient) {
    double oh1[3], oh2[3], diff[3];
    for (int k = 0; k < 3; ++k) {
        oh1[k] = ohh[3+k] - ohh[k];
        oh2[k] = ohh[6+k] - ohh[k];
        diff[k] = g1[k] - g2[k];
    }
    for (int k = 0; k < 3; ++k) {
        const int a = (k+1)%3, b = (k+2)%3;
        const double sum = g1[k] + g2[k];
        const double in_plane = .5 * in_plane_gamma * sum;
        const double h1 = in_plane + out_of_plane_gamma * (oh2[a]*diff[b] - oh2[b]*diff[a]);
        const double h2 = in_plane - out_of_plane_gamma * (oh1[a]*diff[b] - oh1[b]*diff[a]);
        gradient[k] += sum - (h1 + h2);
        gradient[3+k] += h1;
        gradient[6+k] += h2;
    }
}

__device__ inline void dimer_derivatives(const double* xyz, double* scratch, double* row) {
    const double r_oo = distance3(xyz, xyz + 9);
    if (r_oo > r2f) {
        for (int i = 0; i < 28; ++i) row[i] = 0.0;
        return;
    }
    double positions[30], variable[31], slope[31], derivative[31];
    for (int k = 0; k < 18; ++k) positions[k] = xyz[k];
    extraSites(positions, in_plane_gamma, out_of_plane_gamma, positions+18, positions+21);
    extraSites(positions+9, in_plane_gamma, out_of_plane_gamma, positions+24, positions+27);
    for (int j = 0; j < 31; ++j) {
        const Variable v = variables[j];
        const double r = distance3(positions+v.first, positions+v.second);
        double value = exp(v.decay * (v.reference - r));
        if (v.coulomb) {
            const double inv = 1.0 / r;
            value *= inv;
            slope[j] = -(v.decay + inv) * value * inv;
        } else {
            slope[j] = -v.decay * value / r;
        }
        variable[j] = value;
    }
    const double pip = derivative_polynomial(variable, derivative, scratch);
    double grad[30] = {};
    for (int j = 0; j < 31; ++j) {
        const Variable v = variables[j];
        for (int k = 0; k < 3; ++k) {
            const double d = derivative[j] * ((positions[v.first+k] - positions[v.second+k]) * slope[j]);
            grad[v.first+k] += d;
            grad[v.second+k] -= d;
        }
    }
    distribute_lone_pair_gradients(positions, grad+18, grad+21, grad);
    distribute_lone_pair_gradients(positions+9, grad+24, grad+27, grad+9);
    double ds;
    const double sw = switching(r_oo, ds);
    row[0] = sw * pip;
    for (int k = 0; k < 18; ++k) row[1+k] = sw * grad[k];
    const double radial = ds * (pip / r_oo);
    for (int k = 0; k < 3; ++k) {
        const double d = radial * (xyz[k] - xyz[9+k]);
        row[1+k] += d;
        row[10+k] -= d;
    }
    for (int a = 0; a < 3; ++a) {
        for (int b = a; b < 3; ++b) {
            double v = 0.0;
            for (int atom = 0; atom < 6; ++atom) v -= xyz[3*atom+a] * row[1+3*atom+b];
            row[19+3*a+b] = row[19+3*b+a] = v;
        }
    }
}
