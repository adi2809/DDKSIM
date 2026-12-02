#pragma once

#include "future_market.h"
#include <map>
#include <optional>
#include <set>

enum class DecisionStage { program, patient };
enum class DecisionAction { decline, proceed, no_reply };

class ClinicalResponses {
    using Timeline = std::vector<std::pair<Time,double>>;
    std::map<std::tuple<int,int,int,int>,std::array<Timeline,3>> rows;
    bool limited_centers = false;
    std::array<std::set<int>,2> covered_centers;

public:
    ClinicalResponses(const Path& folder,std::size_t centers) {
        if (!std::filesystem::exists(folder/"clinical_responses.tsv")) return;
        auto input=read(folder,"clinical_responses.tsv");
        int stage, center, quality, dcd, action;
        Time seconds;
        double weight;
        while (input>>stage) {
            if (!(input>>center>>quality>>dcd>>seconds>>action>>weight) || stage<0 || stage>1 ||
                center < -1 || (center>=0 && static_cast<std::size_t>(center)>=centers) ||
                quality < -1 || quality>3 || dcd < -1 || dcd>1 || (quality<0)!=(dcd<0) ||
                seconds<0 || seconds>hour+1 || action<0 || action>2 ||
                ((seconds==hour+1)!=(action==static_cast<int>(DecisionAction::no_reply))) ||
                !std::isfinite(weight) || weight<=0 || weight>1)
                throw std::runtime_error("Invalid clinical response distribution");
            rows[{stage,center,quality,dcd}][action].emplace_back(seconds,weight);
        }
        if (!input.eof() || !rows.contains({0,-1,-1,-1}) || !rows.contains({1,-1,-1,-1}))
            throw std::runtime_error("Missing pooled program or patient responses");
        limited_centers=std::filesystem::exists(folder/"clinical_response_centers.tsv");
        if (limited_centers) {
            auto scope=read(folder,"clinical_response_centers.tsv");
            while (scope>>stage) {
                if (!(scope>>center) || stage<0 || stage>1 || center<0 || static_cast<std::size_t>(center)>=centers ||
                    !covered_centers[stage].insert(center).second)
                    throw std::runtime_error("Invalid center scope for a linked clinical response");
            }
            if (!scope.eof() || covered_centers[0].empty() || covered_centers[1].empty())
                throw std::runtime_error("Missing center scope for a clinical response stage");
        }
        for (auto& [key,timelines]:rows) {
            double total=0;
            for (auto& line:timelines) {
                std::sort(line.begin(),line.end());
                double cumulative=0;
                for (auto& [time,p]:line) { cumulative+=p; p=cumulative; }
                total+=cumulative;
            }
            if (std::abs(total-1)>1e-8) throw std::runtime_error("Clinical response probabilities do not sum to one");
        }
    }

    bool active() const { return !rows.empty(); }
    bool scoped() const { return limited_centers; }
    bool applies(DecisionStage stage,int center) const {
        return active() && (!limited_centers || covered_centers[static_cast<int>(stage)].contains(center));
    }

    std::optional<std::pair<Time,bool>> decide(DecisionStage stage,int center,const Donor& donor,
                                               Time elapsed,double multiplier,std::uint64_t key) const {
        int s=static_cast<int>(stage), k=kdpi_group(donor.kdpi), dcd=static_cast<int>(donor.dcd);
        const std::array cells{std::tuple{s,center,k,dcd},std::tuple{s,center,-1,-1},
                               std::tuple{s,-1,k,dcd},std::tuple{s,-1,-1,-1}};
        for (const auto& cell:cells) {
            auto selected=rows.find(cell);
            if (selected==rows.end()) continue;
            const auto& timelines=selected->second;
            const std::array weights{1.,multiplier,1.};
            std::array<double,3> lower{}, mass{};
            for (int action=0;action<3;++action) {
                const auto& line=timelines[action];
                if (line.empty()) continue;
                auto at=std::upper_bound(line.begin(),line.end(),elapsed,[](Time t,const auto& point){ return t<point.first; });
                if (at!=line.begin()) lower[action]=std::prev(at)->second;
                mass[action]=(line.back().second-lower[action])*weights[action];
            }
            double denominator=mass[0]+mass[1]+mass[2];
            if (denominator<=0) continue;
            double pick=draw(key)*denominator;
            for (int action=0;action<2;++action) {
                if (pick<mass[action]) {
                    const auto& line=timelines[action];
                    double coordinate=lower[action]+pick/weights[action];
                    auto chosen=std::upper_bound(line.begin(),line.end(),coordinate,
                        [](double p,const auto& point){ return p<point.second; });
                    if (chosen==line.end()) chosen=std::prev(line.end());
                    return std::pair{chosen->first-std::max<Time>(0,elapsed),action==static_cast<int>(DecisionAction::proceed)};
                }
                pick-=mass[action];
            }
            return std::nullopt;
        }
        return std::nullopt;
    }
};
