#pragma once
// Complete rows can survive a scalar call only if no changed source
// touches the row in EITHER geometry. Include charge-only changes.
struct CleanRows {
    double4* values{};
    const double3* previous{};
    const int* dirty{};
    int size{-1};
};
struct FieldCache {
    Buffer<double4> values;
    Buffer<double> previous;
    Buffer<int> list;
    std::vector<double> charges;
    std::vector<int> dirty;
    bool ready{};
    CleanRows begin(bool matched, int n,const std::vector<unsigned char>& same,const double* q) {
        values.reserve(n); previous.reserve(3*size_t(n));
        dirty.clear();
        if(matched && charges.size()==size_t(n)) {
            for(int j=0;j<n && dirty.size()<=32;++j)
                if(!same[j] || charges[j]!=q[j]) dirty.push_back(j);
        } else matched=false;
        charges.assign(q,q+n);
        CleanRows rows;
        rows.values=values.p;
        if(matched && dirty.size()<=32){
            if(!dirty.empty()) list.upload(dirty.data(),dirty.size());
            rows.previous=reinterpret_cast<double3*>(previous.p);
            rows.dirty=list.p;
            rows.size=int(dirty.size());
        }
        return rows;
    }
};
__device__ inline bool touches(double3 a,double3 b,double3 box,double cutoff2) {
    const double x=image(a.x-b.x,box.x),y=image(a.y-b.y,box.y),z=image(a.z-b.z,box.z);
    return x*x+y*y+z*z<cutoff2;
}
__device__ inline void addReal(int i,double4 v,double* phi,double3* field,double4* realPart) {
    if(realPart) realPart[i]=v;
    else {
        phi[i]+=v.w;
        field[i].x+=v.x; field[i].y+=v.y; field[i].z+=v.z;
    }
}
