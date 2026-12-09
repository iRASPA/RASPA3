// Compile with nvcc -std=c++17 -arch=sm_XX check-co2-spline.cu -lcufft -o check-co2-spline.
#include "../full-electrostatics/co2_reciprocal.cuh"
#include <iomanip>
#include <iostream>
#include <vector>

using co2_reciprocal::cuda_ok;

template <class T> struct DeviceArray {
    T* p{};
    explicit DeviceArray(std::size_t n) { cuda_ok(cudaMalloc(&p, n*sizeof(T)), "allocate fixture"); }
    ~DeviceArray() { if (p) cudaFree(p); }
    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;
};

int main(int argc, char** argv) {
    int overrideReuse = -1;
    if (argc == 2 && (std::string(argv[1]) == "0" || std::string(argv[1]) == "1"))
        overrideReuse = argv[1][0] - '0';
    else if (argc != 1) return 1;
    constexpr int maxSites=15;
    DeviceArray<double> xyz(3*maxSites), charges(maxSites), dipoles(3*maxSites), phi(maxSites), field(3*maxSites);
    co2_reciprocal::Operator op;
    std::cout << std::setprecision(17);
    // Alternately remove and restore sites, including several returns to a previous size
    // after geometry and mesh changes. Unused output slots must retain the sentinel.
    const int counts[] = {6,9,6,9,12,9,6,9,12,15};
    int step=0;
    for (int n : counts) {
        const int mesh[] = {8+(step%3==0 ? 2 : 0),8,8};
        const double cell[] = {18.0,0,0,1.2,17.0+0.1*step,0,0.3,0.7,19.0};
        std::vector<double> coordinates(3*n), mu(3*n), q(n), influence((mesh[0]/2+1)*mesh[1]*mesh[2]);
        for (std::size_t i=0; i<influence.size(); ++i) influence[i]=1.0/(1.0+i%17);
        for (int i=0; i<n; ++i) {
            q[i]=i%3==0 ? 0.7 : -0.35;
            for (int j=0; j<3; ++j) {
                coordinates[3*i+j]=0.3*step+std::fmod((i+1)*(j+2)*1.73,17.3);
                mu[3*i+j]=0.13*std::sin(i+j+step);
            }
        }
        cuda_ok(cudaMemcpy(xyz.p,coordinates.data(),3*n*sizeof(double),cudaMemcpyHostToDevice),"coords");
        cuda_ok(cudaMemcpy(dipoles.p,mu.data(),3*n*sizeof(double),cudaMemcpyHostToDevice),"dipoles");
        cuda_ok(cudaMemcpy(charges.p,q.data(),n*sizeof(double),cudaMemcpyHostToDevice),"charges");
        constexpr double sentinel=123456.75;
        std::vector<double> outputPhi(maxSites,sentinel), outputField(3*maxSites,sentinel);
        cuda_ok(cudaMemcpy(phi.p,outputPhi.data(),maxSites*sizeof(double),cudaMemcpyHostToDevice),"fill phi");
        cuda_ok(cudaMemcpy(field.p,outputField.data(),3*maxSites*sizeof(double),cudaMemcpyHostToDevice),"fill field");
        op.prepare(n,xyz.p,cell,mesh,6,0.25,influence.data(),overrideReuse);
        op.apply(charges.p,dipoles.p,phi.p,field.p);
        cuda_ok(cudaMemcpy(outputPhi.data(),phi.p,maxSites*sizeof(double),cudaMemcpyDeviceToHost),"read phi");
        cuda_ok(cudaMemcpy(outputField.data(),field.p,3*maxSites*sizeof(double),cudaMemcpyDeviceToHost),"read field");
        for (int i=n; i<maxSites; ++i) {
            if (outputPhi[i]!=sentinel) return 2;
            for (int j=0;j<3;++j) if (outputField[3*i+j]!=sentinel) return 3;
        }
        for (int i=0;i<n;++i) {
            std::cout << step << ' ' << i << ' ' << outputPhi[i];
            for (int j=0;j<3;++j) std::cout << ' ' << outputField[3*i+j];
            std::cout << '\n';
        }
        ++step;
    }
}
