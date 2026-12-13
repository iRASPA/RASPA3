#pragma once

// Included inside water_reciprocal, with the same order and axis convention as assign().
template<int Block>
__global__ void convolve_derivatives(Grid g, const double* influence, bool reordered,
                                     cufftDoubleComplex* data, int count, double pi2OverAlpha2,
                                     double* virial) {
    const int lane = threadIdx.x, k = blockIdx.x * Block + lane;
    double terms[6] = {};
    if (k > 0 && k < count) {
        const int half = g.n[0]/2+1;
        const int x = k%half, y = (k/half)%g.n[1], z = k/(half*g.n[1]);
        const bool boundary = x==0 || 2*x==g.n[0];
        double factor;
        if (reordered) {
            factor = influence[k];
        } else {
            factor = influence[(y*half+x)*g.n[2]+z];
            if (boundary) {
                const int yy = (g.n[1]-y)%g.n[1], zz = (g.n[2]-z)%g.n[2];
                factor = 0.5*factor + 0.5*influence[(yy*half+x)*g.n[2]+zz];
            }
        }
        const cufftDoubleComplex f = data[k];
        const double energy = (boundary ? 0.5 : 1.0)*factor*(f.x*f.x + f.y*f.y);
        // k is in cycles/angstrom, as in helPME's convolveEVImpl.
        const double mx = (x >= (g.n[0]+1)/2 ? x-g.n[0] : x)/g.length[0];
        const double my = (y >= (g.n[1]+1)/2 ? y-g.n[1] : y)/g.length[1];
        const double mz = (z >= (g.n[2]+1)/2 ? z-g.n[2] : z)/g.length[2];
        const double scale = 2*energy*(1/(mx*mx+my*my+mz*mz) + pi2OverAlpha2);
        terms[0] = energy-scale*mx*mx;
        terms[1] = -scale*mx*my;
        terms[2] = -scale*mx*mz;
        terms[3] = energy-scale*my*my;
        terms[4] = -scale*my*mz;
        terms[5] = energy-scale*mz*mz;
        data[k] = make_cuDoubleComplex(f.x*factor,f.y*factor);
    } else if (!k) {
        data[0] = make_cuDoubleComplex(0,0);
    }
    __shared__ double shared[6][Block];
    for (int j=0; j<6; ++j) shared[j][lane]=terms[j];
    __syncthreads();
    for (int stride=Block/2; stride; stride/=2) {
        if (lane<stride)
            for (int j=0; j<6; ++j) shared[j][lane] += shared[j][lane+stride];
        __syncthreads();
    }
    if (!lane) {
        int j=0;
        for (int a=0; a<3; ++a) for (int b=a; b<3; ++b,++j) {
            atomicAdd(virial+3*a+b,shared[j][0]);
            if (a!=b) atomicAdd(virial+3*b+a,shared[j][0]);
        }
    }
}

// Derivative of an order-six cardinal B spline, twice, in Cartesian units.
// Its first moment is f+2, with f the same fractional offset used by make_axes.
__device__ void second_derivatives(const Axis& axis, double gridScale, double* out) {
    double f=-2;
    for (int i=1; i<Order; ++i) f += i*axis.value[i];
    f = fmin(1.0,fmax(0.0,f));
    const double u=1-f, f2=f*f, f3=f2*f;
    const double b[4] = {u*u*u/6, (4-6*f2+3*f3)/6, (1+3*f+3*f2-3*f3)/6, f3/6};
    for (int i=0; i<Order; ++i) {
        double d2 = i<4 ? b[i] : 0;
        if (i>=1 && i<=4) d2 -= 2*b[i-1];
        if (i>=2) d2 += b[i-2];
        out[i] = d2*gridScale*gridScale;
    }
}

__global__ void interpolate_derivatives(Grid g, const Axis* axes, const double* mesh,
                                       const double* q, const double* mu, double* phi,
                                       double* grad, double* virial) {
    const int site=blockIdx.x, lane=threadIdx.x;
    const Axis* ax=axes+3*site;
    __shared__ double dd[3][Order];
    if (lane<3) second_derivatives(ax[lane],g.n[lane]/g.length[lane],dd[lane]);
    __syncthreads();
    double v[10]={};
    for (int t=lane; t<Order*Order*Order; t+=Threads) {
        const int x=t%Order, y=(t/Order)%Order, z=t/(Order*Order);
        const int idx=(ax[2].indices[z]*g.n[1]+ax[1].indices[y])*g.n[0]+ax[0].indices[x];
        const double u=mesh[idx], a=ax[0].value[x], b=ax[1].value[y], c=ax[2].value[z];
        const double da=ax[0].gradient[x], db=ax[1].gradient[y], dc=ax[2].gradient[z];
        v[0]+=u*a*b*c;
        v[1]+=u*da*b*c;      v[2]+=u*a*db*c;      v[3]+=u*a*b*dc;
        v[4]+=u*dd[0][x]*b*c; v[5]+=u*da*db*c;     v[6]+=u*da*b*dc;
        v[7]+=u*a*dd[1][y]*c; v[8]+=u*a*db*dc;     v[9]+=u*a*b*dd[2][z];
    }
    __shared__ double sums[10][Threads];
    for (int i=0; i<10; ++i) sums[i][lane]=v[i];
    __syncthreads();
    for (int stride=Threads/2; stride; stride/=2) {
        if (lane<stride) for (int i=0;i<10;++i) sums[i][lane]+=sums[i][lane+stride];
        __syncthreads();
    }
    if (!lane) {
        const double* dip=mu+3*site;
        phi[site]=sums[0][0];
        const int h[3][3]={{4,5,6},{5,7,8},{6,8,9}};
        for (int i=0; i<3; ++i) {
            double gi=q[site]*sums[1+i][0];
            for (int j=0; j<3; ++j) gi+=sums[h[i][j]][0]*dip[j];
            grad[3*site+i]=gi;
            for (int j=0; j<3; ++j)
                atomicAdd(virial+3*i+j,0.5*(sums[1+i][0]*dip[j]+sums[1+j][0]*dip[i]));
        }
    }
}
