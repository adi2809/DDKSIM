#pragma once

#include "combined_kidneys.h"
#include <span>

enum class LiverStatus { meld, peld, adult_1a, pediatric_1a, status_1b };
enum class LiverTerritory { standard, hawaii, puerto_rico };

struct LiverStatusPeriod {
    Time start, end, score_wait, total_wait;
    int score;
    LiverStatus status;
    int diagnosis_points;
    bool exception, renal_eligibility_confirmed, accepts_incompatible;

    bool urgent() const {
        return status!=LiverStatus::meld && status!=LiverStatus::peld;
    }
};

struct LiverRegistration {
    int profile, kidney_listing, recipient;
    Time listed, turns_twelve;
    LiverTerritory territory;
    bool pediatric_at_listing;
    std::vector<LiverStatusPeriod> periods;

    const LiverStatusPeriod* active_period(Time now) const {
        auto next=std::upper_bound(periods.begin(),periods.end(),now,
            [](Time now,const LiverStatusPeriod& period) { return now<period.start; });
        return next!=periods.begin() && now<std::prev(next)->end ? &*std::prev(next) : nullptr;
    }
};

namespace liver_allocation {
enum Condition { score, peld, child_meld, adult_meld, any_1a, adult_1a, child_1a, young_1a, older_1a, status_1b };
enum BloodGroup { all_blood, non_o, o_to_o, o_to_o_or_b, o_to_b, o_to_a_or_ab };
constexpr int islands=-1, nation=100000;
struct Tier { Condition condition; int minimum, miles; BloodGroup blood_group; };
#include "liver_tiers.inc"

inline int blood_match(const Donor& donor,const Candidate& candidate,const LiverStatusPeriod& period) {
    const int source=abo_family(donor.abo), target=abo_family(candidate.abo);
    if (source==target) return 3;
    if (source==0 || target==5) return 2;
    return period.accepts_incompatible && (period.urgent() || period.score>=30) ? 1 : 0;
}

inline int urgent_blood_points(const Donor& donor,const Candidate& candidate,int match) {
    if (match==3) return 10;
    if (match==2 || (match==1 && donor.abo==3 && candidate.abo==0)) return 5;
    return 0;
}

inline bool contains_blood(BloodGroup group,int donor,int recipient) {
    switch (group) {
        case all_blood: return true;
        case non_o: return donor!=0;
        case o_to_o: return donor==0 && recipient==0;
        case o_to_o_or_b: return donor==0 && (recipient==0 || recipient==4);
        case o_to_b: return donor==0 && recipient==4;
        case o_to_a_or_ab: return donor==0 && (recipient==1 || recipient==5);
    }
    return false;
}

inline bool contains_status(Condition condition,const LiverRegistration& entry,const LiverStatusPeriod& period,Time now) {
    switch (condition) {
        case score: return !period.urgent();
        case peld: return period.status==LiverStatus::peld;
        case child_meld: return period.status==LiverStatus::meld && entry.pediatric_at_listing;
        case adult_meld: return period.status==LiverStatus::meld && !entry.pediatric_at_listing;
        case any_1a: return period.status==LiverStatus::adult_1a || period.status==LiverStatus::pediatric_1a;
        case adult_1a: return period.status==LiverStatus::adult_1a;
        case child_1a: return period.status==LiverStatus::pediatric_1a;
        case young_1a: return period.status==LiverStatus::pediatric_1a && now<entry.turns_twelve;
        case older_1a: return period.status==LiverStatus::pediatric_1a && now>=entry.turns_twelve;
        case status_1b: return period.status==LiverStatus::status_1b;
    }
    return false;
}

inline int classification(const Donor& donor,const Candidate& candidate,const LiverRegistration& entry,
                          const LiverStatusPeriod& period,double miles,Time now,bool adult_match=false) {
    if (!blood_match(donor,candidate,period)) return 0;
    const int source=abo_family(donor.abo), target=abo_family(candidate.abo);
    const auto table=donor.dcd || donor.age_months>=70*12 ? std::span<const Tier>(dcd_or_older_donor) :
        adult_match || donor.age_months>=18*12 ? std::span<const Tier>(adult_donor) :
        donor.age_months>=11*12 ? std::span<const Tier>(older_pediatric_donor) : std::span<const Tier>(young_pediatric_donor);
    for (std::size_t index=0;index<table.size();++index) {
        const auto& tier=table[index];
        const bool geographic=tier.miles!=islands ? miles<=tier.miles :
            (entry.territory==LiverTerritory::hawaii && miles<=2400) ||
            (entry.territory==LiverTerritory::puerto_rico && miles<=1100);
        if (geographic && period.score>=tier.minimum && contains_status(tier.condition,entry,period,now) &&
            contains_blood(tier.blood_group,source,target)) return static_cast<int>(index+1);
    }
    return 0;
}

inline bool mandatory_kidney(const LiverRegistration& entry,const LiverStatusPeriod& period,double miles) {
    const bool meld=period.status==LiverStatus::meld;
    return entry.pediatric_at_listing || (period.renal_eligibility_confirmed &&
        ((miles<=150 && meld && period.score>=15) ||
         (miles<=500 && ((meld && period.score>=29) || period.status==LiverStatus::adult_1a))));
}
}
