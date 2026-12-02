#pragma once

#include "future_market.h"

class DonorInterest {
    static constexpr std::size_t nodes = 24;
    struct Point { double cumulative, odds; };
    std::array<std::array<std::array<Point,nodes>,2>,4> fitted{};
    bool enabled = false;

public:
    explicit DonorInterest(const Path& folder) {
        if (!std::filesystem::exists(folder/"donor_interest.tsv")) return;
        auto source=read(folder,"donor_interest.tsv");
        for (int quality=0;quality<static_cast<int>(fitted.size());++quality) {
            for (int dcd=0;dcd<2;++dcd) {
                double previous=0;
                for (int i=0;i<static_cast<int>(nodes);++i) {
                    int observed_quality,observed_dcd,node;
                    auto& point=fitted[quality][dcd][i];
                    if (!(source>>observed_quality>>observed_dcd>>node>>point.cumulative>>point.odds) ||
                        observed_quality!=quality || observed_dcd!=dcd || node!=i ||
                        !std::isfinite(point.cumulative) || point.cumulative<previous || point.cumulative>1 ||
                        !std::isfinite(point.odds) || point.odds<=0)
                        throw std::runtime_error("Malformed shared donor interest model");
                    previous=point.cumulative;
                }
                if (previous!=1) throw std::runtime_error("Shared donor interest probabilities must sum to one");
            }
        }
        std::string extra;
        if (source>>extra) throw std::runtime_error("Unexpected extra shared donor interest parameters");
        enabled=true;
    }

    double draw_odds(const Donor& donor,std::uint64_t key) const {
        if (!enabled) return 1;
        double sample=draw(key);
        const auto& group=fitted[kdpi_group(donor.kdpi)][donor.dcd];
        auto node=std::upper_bound(group.begin(),group.end(),sample,
                                  [](double value,const Point& entry){return value<entry.cumulative;});
        return node->odds;
    }
};
