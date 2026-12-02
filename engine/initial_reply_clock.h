#pragma once

#include "future_market.h"

class InitialReplyClock {
    static constexpr int windows = 4, columns = windows+1, max_notice_age = hour;
    using ClockChange = std::pair<Time,int>;
    std::vector<std::array<ReplyDelays,columns>> delays;
    std::vector<std::vector<ClockChange>> clocks;

public:
    InitialReplyClock(const Path& path,std::size_t centers) {
        bool legacy=std::filesystem::exists(path/"initial_reply_clock.tsv");
        bool local=std::filesystem::exists(path/"initial_local_reply_clock.tsv");
        if ((local && legacy) || local!=std::filesystem::exists(path/"initial_reply_center_clock.tsv"))
            throw std::runtime_error("Inconsistent initial hospital reply clock inputs");
        if (!legacy && !local) return;
        auto input=read(path,local ? "initial_local_reply_clock.tsv" : "initial_reply_clock.tsv");
        delays.resize(reply_rank_bounds.size()+1);
        for (int rank=0;rank<static_cast<int>(delays.size());++rank) {
            for (int window=-1;window<(local ? windows : 0);++window) {
                for (int sample=0;sample<samples;++sample) {
                    int rank_id,window_id=-1,position;
                    auto& pair=delays[rank][window+1][sample];
                    if (!(input>>rank_id) || (local && !(input>>window_id)) ||
                        !(input>>position>>pair[0]>>pair[1]) || rank_id!=rank ||
                        window_id!=window || sample!=position ||
                        pair[0]<0 || pair[1]<0 || pair[0]>48*hour || pair[1]>48*hour)
                        throw std::runtime_error("Malformed initial reply clock");
                }
            }
        }
        std::string extra;
        if (input>>extra) throw std::runtime_error("Unexpected extra initial reply delays");
        if (!local) return;
        clocks.resize(centers);
        auto offsets=read(path,"initial_reply_center_clock.tsv");
        offsets>>std::ws;
        while (!offsets.eof()) {
            int center,adjustment;
            Time second;
            if (!(offsets>>center>>second>>adjustment) || center<0 ||
                static_cast<std::size_t>(center)>=centers || adjustment<-day || adjustment>=2*day)
                throw std::runtime_error("Malformed hospital clock adjustment");
            auto& changes=clocks[center];
            if (changes.empty() ? second!=-max_notice_age : second<=changes.back().first)
                throw std::runtime_error("Unordered or missing hospital clock adjustment");
            changes.emplace_back(second,adjustment);
            offsets>>std::ws;
        }
    }

    bool active() const { return !delays.empty(); }

    int local_window(int center,Time notice) const {
        if (clocks.empty() || clocks[center].empty()) return -1;
        const auto& changes=clocks[center];
        auto next=std::upper_bound(changes.begin(),changes.end(),notice,
            [](Time second,const ClockChange& change){ return second<change.first; });
        if (next==changes.begin()) return -1;
        Time seconds=(notice+std::prev(next)->second)%day;
        if (seconds<0) seconds+=day;
        return static_cast<int>(seconds/(day/windows));
    }

    const ReplyDelays& at(int rank,int center,Time notice) const {
        return delays[reply_rank_group(rank)][local_window(center,notice)+1];
    }
};
