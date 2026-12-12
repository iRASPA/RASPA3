#pragma once

#include <cstddef>
#include <climits>
#include <vector>

namespace raspa_mixed_real
{
using std::size_t;
struct Row {
    int base, stride, end;
};
struct Pair {
    int base, stride;
    double x, y, z, radial, iso;
};

// Convert MBX's upper triangle into two directed rows. The CUDA kernel has one
// writer per site, and does not need atomics or species-dependent pair rules.
struct Matrix {
    std::vector<Row> rows;
    std::vector<Pair> pairs;
    template<class Groups, class Tables>
    bool pack(const Groups& groups, const std::vector<size_t>& sites, const Tables& tables,
              size_t dimensions, bool explicitCharges) {
        if (!dimensions || dimensions % 3 || dimensions > INT_MAX) return false;
        const size_t count = dimensions / 3;
        size_t m=0, types=explicitCharges ? 1 : 0;
        for (const auto& group : groups) {
            if (!group.second || group.second > sites.size()-m || sites[m] > count) return false;
            types += sites[m];
            m += group.second;
        }
        if (!types || m != sites.size() || tables.size()/types < count) return false;
        rows.clear();
        pairs.clear();
        std::vector<std::vector<Pair>> edges(count);
        size_t mon1=0, site1=0, total=0;
        for (size_t a=0; a<groups.size(); ++a) {
            const size_t s=sites[mon1], n=groups[a].second;
            if (s > (count-site1)/n) return false;
            for (size_t u=0; u<n; ++u)
                for (size_t i=0; i<s; ++i)
                    rows.push_back({int(3*site1+3*i*n+u),int(n),0});
            size_t mon2=mon1, site2=site1, jtype=0;
            for (size_t b=a; b<groups.size(); ++b) {
                const size_t t=sites[mon2], k=groups[b].second;
                if (t > (count-site2)/k) return false;
                for (size_t u=0; u<n; ++u) {
                    for (size_t i=0; i<s; ++i) {
                        const size_t from=site1+u*s+i;
                        for (size_t j=0; j<t; ++j) {
                            const auto* info=tables[from*types+jtype+j];
                            if (!info) return false;
                            const size_t len=info->good_mon2_size;
                            if (info->good_mon2.size()<len || info->rijx.size()<len || info->rijy.size()<len ||
                                info->rijz.size()<len || info->ts2x.size()<len || info->s1r3.size()<len) return false;
                            for (size_t p=0; p<len; ++p) {
                                const size_t v=info->good_mon2[p];
                                if (v>=k || total>INT_MAX-2) return false;
                                const size_t to=site2+v*t+j;
                                Pair pair{int(3*site2+3*j*k+v),int(k),info->rijx[p],info->rijy[p],
                                          info->rijz[p],info->ts2x[p],info->s1r3[p]};
                                edges[from].push_back(pair);
                                pair.base=rows[from].base;
                                pair.stride=rows[from].stride;
                                edges[to].push_back(pair);
                                total+=2;
                            }
                        }
                    }
                }
                mon2+=k; site2+=t*k; jtype+=t;
            }
            mon1+=n; site1+=s*n;
        }
        if (site1!=count || !total) return false;
        pairs.reserve(total);
        for (size_t i=0; i<count; ++i) {
            pairs.insert(pairs.end(),edges[i].begin(),edges[i].end());
            rows[i].end=int(pairs.size());
        }
        return true;
    }
};

#ifdef __CUDACC__
__device__
#endif
inline double component(const Pair* pairs, const double* input, int begin, int end, int axis) {
    double result=0.;
    for (int k=begin; k<end; ++k) {
        const Pair& p=pairs[k];
        const double f=p.radial*(axis==0 ? p.x : (axis==1 ? p.y : p.z));
        result += (f*p.x-(axis==0 ? p.iso : 0.))*input[p.base] +
                  (f*p.y-(axis==1 ? p.iso : 0.))*input[p.base+p.stride] +
                  (f*p.z-(axis==2 ? p.iso : 0.))*input[p.base+2*p.stride];
    }
    return result;
}
}  // namespace raspa_mixed_real
