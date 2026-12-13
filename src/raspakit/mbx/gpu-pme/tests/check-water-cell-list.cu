// Build alongside a full CUDA companion with nvcc -std=c++17 -O3 -arch=sm_XX
// tests/check-water-cell-list.cu -L$libdir -lmbx_guest_pme_cuda -lcufft -o check-water-cell-list.
// Compare periodic MB-pol permanent fields and ordered SCF tensor rows against
// the dense kernel. Synthetic charges/site coordinates isolate the pair builder.
#include "../full-electrostatics/full_water.cu"
#include <iostream>
#include <vector>
#include <limits>

// This standalone test includes the kernel translation unit. The complete-solve counter
// is hidden in the shared library. Calling it would mean this fixture ran a full solve.
#include <cstdlib>
void mbx_gpu::add_completed_call() noexcept { std::abort(); }

using full_electrostatics::Buffer;
using water_full::TensorPair;

template<class T> std::vector<T> read(const Buffer<T>& src,size_t n) {
    std::vector<T> result(n);
    water_full::check(cudaMemcpy(result.data(),src.p,n*sizeof(T),cudaMemcpyDeviceToHost),"read result");
    return result;
}

struct Output {
    std::vector<double> potential;
    std::vector<double3> field;
    std::vector<TensorPair> pairs;
    std::vector<int> counts;
};

template<bool useCells> Output evaluate(const std::vector<double3>& r,const double* L,double cutoff,
                                        water_cells::List& list,bool exact) {
    const int n=static_cast<int>(r.size());
    std::vector<double> q(n),f(n),zeros(n);
    std::vector<double3> blank(n);
    Buffer<double3> xyz,field;
    Buffer<double> charge,factor,phi;
    Buffer<int> counts;
    Buffer<TensorPair> pairs;
    for(int i=0;i<n;++i) {
        // Ordered O, H, H, M; the M site participates in the permanent fields.
        q[i]=i%4==0 ? 0.0 : i%4==3 ? -1.10 : 0.55;
        f[i]=i%4==3 ? 0. : 0.8;
    }
    xyz.upload(r.data(),n); charge.upload(q.data(),n); factor.upload(f.data(),n);
    phi.upload(zeros.data(),n); field.upload(blank.data(),n);
    if(exact) {counts.reserve(n); pairs.reserve(size_t(n)*n);}
    water_cells::View view{};
    if(useCells) {
        double maxCoordinate=0;
        for(const auto &v:r) maxCoordinate=std::max({maxCoordinate,std::abs(v.x),std::abs(v.y),std::abs(v.z)});
        view=list.prepare(n,xyz.p,L,cutoff,maxCoordinate);
        if(!view.bins) throw std::runtime_error("water cell-list fallback in fixture");
    }
    auto launch = [&](auto mask) {
        water_full::real_permanent<false,false,false,false><<<n,water_full::threads>>>(
            n,xyz.p,charge.p,factor.p,make_double3(L[0],L[1],L[2]),cutoff*cutoff,0.4,0.4,1.2254167024651776,
            exact,phi.p,field.p,pairs.p,counts.p,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,
            water_full::CleanRows{},false,mask);
    };
    if constexpr (useCells) launch(view);
    else launch(periodic_cells::Dense{});
    water_full::check(cudaGetLastError(),"water real-space kernel");
    Output o{read(phi,n),read(field,n),{},{}};
    if(exact) {o.pairs=read(pairs,size_t(n)*n); o.counts=read(counts,n);}
    return o;
}

void same(double a,double b) {
    if(!(a==b || (std::isnan(a) && std::isnan(b)))) throw std::runtime_error("field or tensor mismatch");
}

int main() {
    water_cells::List list;
    if (mbx_gpu_set_water_real_space_cell_list(1) || !mbx_gpu_set_water_real_space_cell_list(0) ||
        mbx_gpu_set_water_real_space_cell_list(0)) throw std::runtime_error("water cell list failed to restore");
    long long checked=0;
    for(int k=0;k<6;++k) {
        const double L[3]={24.85,25.2,k==4?40.5:25.5};
        // Includes 12 A, close to half the shortest box length.
        const double cutoff=k==2?12.0:9.0;
        const int nmol=k%2?67:69, n=4*nmol;
        std::vector<double3> r(n);
        for(int m=0;m<nmol;++m) {
            double x=L[0]*(std::fmod(m*0.271828,1.0)-0.5), y=L[1]*std::fmod(m*0.141421,1.0);
            double z=L[2]*std::fmod(m*0.618034,1.0);
            r[4*m]=make_double3(x,y,z); r[4*m+1]=make_double3(x+.96,y,z);
            r[4*m+2]=make_double3(x-.24,y+.93,z); r[4*m+3]=make_double3(x+.10,y+.13,z);
            if(m%5==0) r[4*m+2].y-=L[1];
        }
        r[0]=make_double3(0,0,0);
        r[4]=make_double3(cutoff-1e-10+L[0],0,0);
        r[8]=make_double3(cutoff+1e-10,0,0);
        r[12]=make_double3(-std::numeric_limits<double>::denorm_min(),1,2);
        if(k==3) r[16]=r[1]; // singular charged H vs another molecule's O
        const bool exact=k!=5;
        const auto a=evaluate<false>(r,L,cutoff,list,exact);
        const auto b=evaluate<true>(r,L,cutoff,list,exact);
        if(k==3 && !std::isnan(b.potential[1])) throw std::runtime_error("lost intermolecular singularity");
        if(a.counts!=b.counts) throw std::runtime_error("SCF neighbor counts differ");
        for(int i=0;i<n;++i) {
            same(a.potential[i],b.potential[i]);
            same(a.field[i].x,b.field[i].x); same(a.field[i].y,b.field[i].y); same(a.field[i].z,b.field[i].z);
            if(!exact) continue;
            for(int j=0;j<a.counts[i];++j) {
                const auto& p=a.pairs[size_t(i)*n+j]; const auto& q=b.pairs[size_t(i)*n+j];
                if(p.source!=q.source) throw std::runtime_error("SCF tensor order differs");
                same(p.r.x,q.r.x); same(p.r.y,q.r.y); same(p.r.z,q.r.z);
                same(p.radial,q.radial); same(p.iso,q.iso); ++checked;
            }
        }
    }
    const double L[3]={25,25,25};
    if(water_cells::gridFor(2048,L,9.0,1e15).slabs || list.builds!=6 || list.fallbacks)
        throw std::runtime_error("unexpected water cell-list counters or extreme-coordinate fallback");
    std::cout<<"6 water site sets matched; "<<checked<<" ordered SCF tensors matched\n";
}
