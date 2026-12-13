// Build alongside a full CUDA companion with nvcc -std=c++17 -O3 -arch=sm_XX
// tests/check-co2-cell-list.cu -L$libdir -lmbx_guest_pme_cuda -lcufft -o check-co2-cell-list.
// The fixture directly exercises the permanent potential/field and SCF tensor-builder kernels.
#include "../full-electrostatics/full_co2.cu"
#include <array>
#include <iostream>
#include <vector>
#include <limits>

// This standalone test includes the kernel translation unit. The complete-solve counter
// is hidden in the shared library. Calling it would mean this fixture ran a full solve.
#include <cstdlib>
void mbx_gpu::add_completed_call() noexcept { std::abort(); }

using full_electrostatics::Buffer;
using co2_full::TensorPair;

template<class T> std::vector<T> read(const Buffer<T>& src,size_t n) {
    std::vector<T> result(n);
    co2_full::check(cudaMemcpy(result.data(),src.p,n*sizeof(T),cudaMemcpyDeviceToHost),"read result");
    return result;
}

struct Output {
    std::vector<double> potential;
    std::vector<double3> field;
    std::vector<TensorPair> pairs;
    std::vector<int> counts;
};

template<bool cells> Output evaluate(const std::vector<double3>& coords,co2_full::Cell box,
                                     double cutoff,periodic_cells::List& list,bool singular) {
    const int n=static_cast<int>(coords.size());
    std::vector<double> q(n),f(n),zeros(n);
    std::vector<double3> zeroField(n);
    Buffer<double3> xyz,field,hostField;
    Buffer<double> charge,factor,phi,hostPhi;
    Buffer<int> counts;
    Buffer<TensorPair> pairs;
    for(int i=0;i<n;++i) {
        q[i]=i%3==0 ? 0.7 : -0.35;
        f[i]=i%4==0 ? 0. : 0.8;
    }
    xyz.upload(coords.data(),n);
    charge.upload(q.data(),n); factor.upload(f.data(),n);
    hostPhi.upload(zeros.data(),n); hostField.upload(zeroField.data(),n);
    phi.upload(zeros.data(),n); field.upload(zeroField.data(),n);
    counts.reserve(n); pairs.reserve(size_t(n)*n);
    periodic_cells::View view{};
    if(cells) {
        double maxCoordinate=0;
        for(auto r:coords) maxCoordinate=std::max({maxCoordinate,std::abs(r.x),std::abs(r.y),std::abs(r.z)});
        view=list.prepare(n,xyz.p,box.inv,cutoff,maxCoordinate);
        if(!view.siteBins) throw std::runtime_error("expected active GPU bins");
    }
    auto launch = [&](auto mask) {
        co2_full::real_permanent<false,false,false><<<n,co2_full::threads>>>(
            n,xyz.p,charge.p,factor.p,box,hostPhi.p,hostField.p,cutoff*cutoff,0.4,0.4,1.2254167024651776,
            true,false,phi.p,field.p,pairs.p,counts.p,nullptr,nullptr,nullptr,nullptr,nullptr,mask);
    };
    if constexpr (cells) launch(view);
    else launch(periodic_cells::Dense{});
    co2_full::check(cudaGetLastError(),"CO2 real-space kernel");
    auto potential=read(phi,n);
    if(singular && !std::isnan(potential[0])) throw std::runtime_error("lost singularity of coincident sites");
    return {potential,read(field,n),read(pairs,size_t(n)*n),read(counts,n)};
}

void same(double a,double b) {
    if(!(a==b || (std::isnan(a) && std::isnan(b)))) throw std::runtime_error("numerical or ordering difference");
}

int main() {
    // Lower-triangular lattice vectors with unequal heights. The short dimension has
    // only two bins, so wrap-around must not double count any source.
    co2_full::Cell cell{{60,0,0,-17,46,0,5,2,24},
                         {1./60,0,0,17./(60*46),1./46,0,
                          -(5.+34./46)/(60*24),-2./(46*24),1./24}};
    constexpr double cutoff=9.0;
    periodic_cells::List list{"CO2"};
    if (mbx_gpu_set_co2_real_space_cell_list(1) || !mbx_gpu_set_co2_real_space_cell_list(0) ||
        mbx_gpu_set_co2_real_space_cell_list(0)) throw std::runtime_error("CO2 cell list failed to restore");
    long long checked=0;
    for(int k=0;k<5;++k) {
        // Grow, shrink, restore, rotate; cross the 128-source tile boundary on every trial.
        const int n=k%2==0 ? 267 : 261;
        std::vector<double3> r(n);
        for(int i=0;i<n;++i) {
            const double a=std::fmod(i*0.271828,1.0)-0.5;
            const double b=std::fmod(i*0.141421,1.0)-0.5;
            const double c=std::fmod(i*0.618034,1.0)-0.5;
            r[i]=make_double3(a*60.-17.*b+5.*c,46.*b+2.*c,24.*c);
            if(i%11==0) { r[i].x-=17.; r[i].y+=46.; }
        }
        if(k==1) { r[23].x+=0.12; r[23].y-=0.08; }
        r[0]=make_double3(0,0,0);
        r[3]=make_double3(60.+std::nextafter(cutoff,0.0),0,0);
        r[6]=make_double3(0,cutoff*(1.0-1e-12),0);
        r[9]=make_double3(0,cutoff*(1.0+1e-12),0);
        r[12]=make_double3(-std::numeric_limits<double>::denorm_min(),2,2);
        const bool singular=k==3;
        if(singular) r[15]=r[0];
        auto dense=evaluate<false>(r,cell,cutoff,list,singular);
        auto bins=evaluate<true>(r,cell,cutoff,list,singular);
        for(int i=0;i<n;++i) {
            same(dense.potential[i],bins.potential[i]);
            same(dense.field[i].x,bins.field[i].x); same(dense.field[i].y,bins.field[i].y);
            same(dense.field[i].z,bins.field[i].z);
            if(dense.counts[i]!=bins.counts[i]) throw std::runtime_error("neighbor count");
            for(int j=0;j<dense.counts[i];++j) {
                const TensorPair& a=dense.pairs[size_t(i)*n+j];
                const TensorPair& b=bins.pairs[size_t(i)*n+j];
                if(a.source!=b.source) throw std::runtime_error("tensor source order");
                same(a.r.x,b.r.x); same(a.r.y,b.r.y); same(a.r.z,b.r.z);
                same(a.radial,b.radial); same(a.iso,b.iso); ++checked;
            }
        }
    }
    const auto small=periodic_cells::gridFor(267,cell.inv,cutoff,1e15);
    if(small.count()!=1 || list.builds!=5) throw std::runtime_error("distant-coordinate fallback or builds");
    std::cout<<"5 matched site sets; "<<checked<<" ordered tensors; all permanent potentials and fields matched\n";
}
