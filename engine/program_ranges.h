#pragma once
#include "future_market.h"

constexpr std::array program_range_size_edges{3,10,25,50};
constexpr int program_range_size_groups=program_range_size_edges.size()+1;

struct ProgramRangePattern {
    int candidates=0, affected=0;
    std::vector<std::pair<int,int>> intervals;

    std::vector<int> positions(int count) const {
        const int upper=affected<candidates && count>2 ? count-1 : count;
        const int target=std::clamp(static_cast<int>(std::lround(static_cast<double>(count)*affected/candidates)),2,upper);
        std::vector<std::pair<std::int64_t,int>> overlap;
        overlap.reserve(count);
        std::size_t interval=0;
        for (int i=0;i<count;++i) {
            const auto left=static_cast<std::int64_t>(i)*candidates;
            const auto right=left+candidates;
            while (interval<intervals.size() && static_cast<std::int64_t>(intervals[interval].second)*count<=left)
                ++interval;
            std::int64_t length=0;
            for (auto j=interval;j<intervals.size();++j) {
                const auto begin=static_cast<std::int64_t>(intervals[j].first)*count;
                if (begin>=right) break;
                const auto end=static_cast<std::int64_t>(intervals[j].second)*count;
                length+=std::min(end,right)-std::max(begin,left);
            }
            overlap.emplace_back(-length,i);
        }
        std::partial_sort(overlap.begin(),overlap.begin()+target,overlap.end());
        std::vector<int> selected;
        selected.reserve(target);
        for (int i=0;i<target;++i) selected.push_back(overlap[i].second);
        std::sort(selected.begin(),selected.end());
        return selected;
    }
};

class ProgramRanges {
public:
    struct Group {
        double probability=0;
        std::array<ProgramRangePattern,samples> patterns;
    };

    explicit ProgramRanges(const Path& path) {
        if (!std::filesystem::exists(path/"program_ranges.tsv")) return;
        auto input=read(path,"program_ranges.tsv");
        groups.resize(3*program_range_size_groups);
        for (int phase=0;phase<3;++phase) {
            for (int group=0;group<program_range_size_groups;++group) {
                auto& cell=groups[phase*program_range_size_groups+group];
                for (int sample=0;sample<samples;++sample) {
                    auto& pattern=cell.patterns[sample];
                    int phase_id,group_id,position,segments;
                    double probability;
                    if (!(input>>phase_id>>group_id>>position>>probability>>pattern.candidates>>segments) ||
                        phase_id!=phase || group_id!=group || position!=sample || !std::isfinite(probability) ||
                        probability<0 || probability>1 || (sample>0 && probability!=cell.probability) ||
                        pattern.candidates<2 || segments<1 || segments>pattern.candidates)
                        throw std::runtime_error("Malformed program range response model");
                    cell.probability=probability;
                    int previous=-1;
                    for (int i=0;i<segments;++i) {
                        int start,end;
                        if (!(input>>start>>end) || start<0 || start<=previous || end<=start || end>pattern.candidates)
                            throw std::runtime_error("Invalid program range interval");
                        pattern.intervals.emplace_back(start,end);
                        pattern.affected+=end-start;
                        previous=end;
                    }
                    if (pattern.affected<2) throw std::runtime_error("A range response must affect at least two entries");
                }
            }
        }
        std::string extra;
        if (input>>extra) throw std::runtime_error("Unexpected extra program range samples");
    }

    bool active() const { return !groups.empty(); }

    const Group& group(Time elapsed,int size) const {
        int phase=elapsed<=0 ? 0 : 1+(elapsed>=6*hour);
        auto cell=std::lower_bound(program_range_size_edges.begin(),program_range_size_edges.end(),size)-
                  program_range_size_edges.begin();
        return groups[phase*program_range_size_groups+cell];
    }

private:
    std::vector<Group> groups;
};
