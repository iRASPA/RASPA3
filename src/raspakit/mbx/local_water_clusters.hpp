// Energy-only MB-pol dimers and trimers for a single moved water, in kcal/mol and Angstrom.
// Callers supply one all-local h2o run in MBX input order (O,H,H). No MBX state is shared across slots.
#pragma once

#include "bblock/system.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <vector>

namespace raspa_water_clusters {

inline bool requested() {
    const char* flag = std::getenv("MBX_LOCAL_WATER_CLUSTERS");
    return flag && std::strcmp(flag, "1") == 0;
}

inline bool supported(bblock::System& system) {
    if (std::strcmp(MBX_VERSION, "1.4.0") != 0) return false;
    const auto box = system.GetBox();
    const double r2 = system.Get2bCutoff(), r3 = system.Get3bCutoff();
    if (box.size() != 9 || !(r2 > 0 && r3 > 0) ||
        !system.Get2bIgnorePoly().empty() || !system.Get3bIgnorePoly().empty()) return false;
    const double diameter = 2 * std::max(r2, r3);
    for (std::size_t i = 0; i < 9; ++i) {
        if (i % 4 == 0 ? !(box[i] > diameter) : box[i] != 0) return false;
    }
    return true;
}

// At least one edge of a contributing dimer or trimer joins the moved monomer to the native
// cluster's center, unless the center is the moved monomer itself. A conservative O(N) scan
// selects centers only. Native AddClusters still decides membership using its literal cutoff
// and picks the tagged anchor of a triangle and the central monomer of an open wedge.
inline double incidentEnergy(const std::vector<double>& xyz, std::size_t moved, std::size_t order,
                             double cutoff, const std::vector<double>& box, const std::vector<double>& inverse) {
    const std::size_t n = xyz.size() / 9;
    std::vector<std::size_t> centers, first(n), local(n, 1);
    std::vector<int> tags(3 * n);
    std::iota(tags.begin(), tags.end(), 1);
    const double padding = 64 * std::numeric_limits<double>::epsilon() * std::max({box[0], box[4], box[8]});
    const double radius = cutoff + padding;
    for (std::size_t i = 0; i < n; ++i) {
        first[i] = 3 * i;
        double d2 = 0;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const double length = box[4 * axis];
            double d = xyz[9 * i + axis] - xyz[9 * moved + axis];
            d -= length * std::nearbyint(d / length);
            d2 += d * d;
        }
        if (d2 <= radius * radius) centers.push_back(i);
    }

    std::vector<std::size_t> clusters;
    systools::AddClusters(order, cutoff, centers, n, true, box, inverse, xyz, first, local, tags, clusters, false);
    std::array<std::vector<double>, 3> coords;
    double sum = 0;
    // Match Get2B/Get3B's eight-cluster scalar batches; both use these same PIP dispatchers.
    const auto flush = [&] {
        const std::size_t count = coords[0].size() / 9;
        if (count == 0) return;
        if (order == 2) {
            systools::GetCloseDimerImage(box, inverse, 3, 3, count, coords[0].data(), coords[1].data());
            sum += e2b::get_2b_energy("h2o", "h2o", count, coords[0], coords[1]);
        } else {
            systools::GetCloseTrimerImage(box, inverse, 3, 3, 3, count, coords[0], coords[1], coords[2]);
            sum += e3b::get_3b_energy("h2o", "h2o", "h2o", count, coords[0], coords[1], coords[2]);
        }
        for (auto& c : coords) c.clear();
    };
    for (std::size_t i = 0; i < clusters.size(); i += order) {
        const auto begin = clusters.begin() + i, end = begin + order;
        if (std::find(begin, end, moved) == end) continue;
        for (std::size_t m = 0; m < order; ++m) {
            auto atom = xyz.begin() + 9 * clusters[i + m];
            coords[m].insert(coords[m].end(), atom, atom + 9);
        }
        if (coords[0].size() == 8 * 9) flush();
    }
    flush();
    return sum;
}

struct Snapshot {
    std::vector<double> xyz;
    double energy;
    std::size_t depth;
};

struct Cache {
    // The accepted state remains usable after a rejected trial. Caches for the two terms
    // are separate because native MBX reimages coordinates at the start of each term.
    std::vector<Snapshot> states;

    double evaluate(bblock::System& system, std::size_t order, std::size_t& updates, std::size_t& rebuilds) {
        const auto box = system.GetBox(), inverse = InvertUnitCell(box);
        auto xyz = system.GetRealXyz();
        const std::size_t n = xyz.size() / 9;
        std::vector<std::size_t> first(n);
        for (std::size_t i = 0; i < n; ++i) first[i] = 3 * i;
        // Produce the exact coordinates that the native term will use, without modifying
        // the system until the evaluator has been chosen. Unchanged monomers must match
        // coordinate-for-coordinate, including their native periodic images.
        systools::FixMonomerCoordinates(xyz, box, inverse, std::vector<std::size_t>(n, 3), first);
        const double cutoff = order == 2 ? system.Get2bCutoff() : system.Get3bCutoff();
        for (auto it = states.begin(); it != states.end(); ++it) {
            if (it->xyz.size() != xyz.size()) continue;
            auto difference = std::mismatch(xyz.begin(), xyz.end(), it->xyz.begin()).first;
            if (difference == xyz.end()) {
                system.SetPBC(box);
                std::rotate(states.begin(), it, it + 1);
                return states.front().energy;
            }
            if (it->depth >= 32) continue;
            const std::size_t moved = static_cast<std::size_t>(difference - xyz.begin()) / 9;
            const std::size_t end = 9 * (moved + 1);
            if (!std::equal(xyz.begin() + end, xyz.end(), it->xyz.begin() + end)) continue;
            const double before = incidentEnergy(it->xyz, moved, order, cutoff, box, inverse);
            const double after = incidentEnergy(xyz, moved, order, cutoff, box, inverse);
            // Rebase when the estimated rounding of the outer subtraction and summation,
            // amplified by the depth, exceeds 1e-8 kcal/mol (e.g. an overlap).
            const double roundoff = 16 * std::numeric_limits<double>::epsilon() * (it->depth + 1) *
                                    (std::abs(it->energy) + std::abs(before) + std::abs(after));
            if (!(roundoff < 1e-8)) break;
            const double energy = it->energy + (after - before);
            const std::size_t depth = it->depth + 1;
            system.SetPBC(box);
            std::rotate(states.begin(), it, it + 1);
            remember(std::move(xyz), energy, depth);
            ++updates;
            return energy;
        }
        const double energy = order == 2 ? system.TwoBodyEnergy(false) : system.ThreeBodyEnergy(false);
        remember(std::move(xyz), energy, 0);
        ++rebuilds;
        return energy;
    }

    void remember(std::vector<double> xyz, double energy, std::size_t depth) {
        if (states.size() == 3) states.pop_back();
        states.insert(states.begin(), Snapshot{std::move(xyz), energy, depth});
    }
};
}  // namespace raspa_water_clusters
