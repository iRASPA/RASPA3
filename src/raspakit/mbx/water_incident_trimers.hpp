// Incident oxygen trimers in an orthorhombic, all-local MB-pol box. The result contains
// only triples touching a changed monomer. Whole-list construction remains with MBX.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace raspa_water_clusters {
inline bool incidentTrimerList(const std::vector<double>& xyz, const std::vector<double>& box,
                              double cutoff, const std::vector<std::size_t>& centers,
                              const std::vector<bool>& changed, std::vector<std::size_t>& triples) {
    using Point = std::array<double,3>;
    using Cell = std::array<std::size_t,3>;
    const std::size_t n=xyz.size()/9;
    // The bins are at least as wide as the largest distance the test below takes for a neighbour or hands back
    // (the cutoff with its tolerance band), and wider by the rounding of a bin index. With a width of exactly the
    // cutoff (a box of 44 with a cutoff of 4: eleven bins of 4), a molecule just below 8 was put in bin 1 and one
    // just below 12, rounded up, in bin 3: closer than the cutoff, two bins apart, and so never compared.
    double maxCoordinate=std::max({1.0,box[0],box[4],box[8]});
    for(std::size_t i=0;i<n;++i)
        for(std::size_t a=0;a<3;++a)maxCoordinate=std::max(maxCoordinate,std::abs(xyz[9*i+a]));
    const double r2=cutoff*cutoff;
    const double tolerance=512*std::numeric_limits<double>::epsilon()*maxCoordinate*std::max(1.,cutoff);
    const double binWidth=std::sqrt(r2+tolerance)+64*std::numeric_limits<double>::epsilon()*maxCoordinate;
    Cell dim{};
    std::size_t count=1;
    for(std::size_t a=0;a<3;++a) {
        const double length=box[4*a],cells=std::floor(length/binWidth);
        if(!std::isfinite(cells)||cells<2||cells>static_cast<double>(n))return false;
        dim[a]=static_cast<std::size_t>(cells);
        if(dim[a]>std::max<std::size_t>(n,64)*4/count)return false;
        count*=dim[a];
    }
    std::vector<Cell> bins(n);
    std::vector<std::size_t> heads(count,n), links(n);
    auto index=[&](const Cell& cell){return (cell[0]*dim[1]+cell[1])*dim[2]+cell[2];};
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t a=0;a<3;++a){
            const double x=xyz[9*i+a],fraction=x/box[4*a];
            if(!std::isfinite(fraction)||std::abs(fraction)>4)return false;
            bins[i][a]=std::min(dim[a]-1,static_cast<std::size_t>((fraction-std::floor(fraction))*dim[a]));
        }
        auto& head=heads[index(bins[i])];links[i]=head;head=i;
    }
    struct Neighbor {std::size_t id;Point dr;};
    std::vector<Neighbor> neighbors;
    for(auto c:centers){
        neighbors.clear();
        Cell visited[27];std::size_t used=0;
        for(int x=-1;x<=1;++x)for(int y=-1;y<=1;++y)for(int z=-1;z<=1;++z){
            const int offsets[3]={x,y,z};Cell cell{};
            for(std::size_t a=0;a<3;++a)cell[a]=(bins[c][a]+dim[a]+offsets[a])%dim[a];
            if(std::find(visited,visited+used,cell)!=visited+used)continue;
            visited[used++]=cell;
            for(auto j=heads[index(cell)];j<n;j=links[j]){
                if(j==c)continue;
                Point dr{};double d2=0;
                for(std::size_t a=0;a<3;++a){
                    const double d=xyz[9*j+a]-xyz[9*c+a],len=box[4*a];
                    dr[a]=d-len*std::nearbyint(d/len);d2+=dr[a]*dr[a];
                }
                // Delegate boundary cases to the original tree's wrapped images and comparisons.
                if(std::abs(d2-r2)<=tolerance){triples.clear();return false;}
                if(d2<r2)neighbors.push_back({j,dr});
            }
        }
        for(std::size_t j=0;j<neighbors.size();++j)for(std::size_t k=j+1;k<neighbors.size();++k){
            const auto& a=neighbors[j];const auto& b=neighbors[k];
            if(!changed[c]&&!changed[a.id]&&!changed[b.id])continue;
            // MBX tests the distance between the two images already selected at this center.
            // A new nearest-image choice for that edge could change the center of a wedge.
            double d2=0;
            for(std::size_t axis=0;axis<3;++axis){const double v=a.dr[axis]-b.dr[axis];d2+=v*v;}
            if(std::abs(d2-r2)<=tolerance){triples.clear();return false;}
            if(d2>r2||(c<a.id&&c<b.id))triples.insert(triples.end(),{c,a.id,b.id});
        }
    }
    return true;
}
}  // namespace raspa_water_clusters
