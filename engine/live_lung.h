#pragma once

#include "combined_kidneys.h"

struct LungStatusPeriod {
    Time start, end;
    double non_distance_points;
    bool renal_eligibility_confirmed, intended_incompatible;
};

struct LungRegistration {
    int profile, kidney_listing, recipient, acceptable_lungs;
    Time listed;
    bool pediatric_at_listing, prior_living_donor;
    std::vector<LungStatusPeriod> periods;

    const LungStatusPeriod* active_period(Time now) const {
        auto next=std::upper_bound(periods.begin(),periods.end(),now,
            [](Time now,const LungStatusPeriod& period) { return now<period.start; });
        return next!=periods.begin() && now<std::prev(next)->end ? &*std::prev(next) : nullptr;
    }

    int select_lungs(int available) const {
        if (available==3 && (acceptable_lungs&4)) return 3;
        return (available&acceptable_lungs&1) ? 1 : (available&acceptable_lungs&2);
    }
};

namespace lung_allocation {
inline double placement_points(double miles) {
    // OPTN Table 21-3. Interpolation is linear between these breakpoints.
    constexpr std::array distances{0.,50.,100.,150.,250.,400.,1000.,5181.};
    constexpr std::array points{15.,14.7,13.2,13.05,12.9,12.75,3.75,0.};
    auto right=std::lower_bound(distances.begin()+1,distances.end(),miles);
    if (right==distances.end()) return 0;
    auto index=right-distances.begin();
    return std::lerp(points[index-1],points[index],(miles-distances[index-1])/(distances[index]-distances[index-1]));
}

inline double patient_points(int blood_type,bool pediatric,bool prior_living_donor) {
    constexpr std::array blood_points{4.7222,.2864,.2864,.2864,2.1138,0.,0.,0.};
    return blood_points[blood_type]+(pediatric ? 18.8889 : 0.)+(prior_living_donor ? 4.7222 : 0.);
}

inline bool compatible(const Donor& donor,const Candidate& candidate,const LungStatusPeriod& period) {
    const int source=abo_family(donor.abo), target=abo_family(candidate.abo);
    return source==0 || source==target || target==5 || period.intended_incompatible;
}

inline bool kidney_priority(const LungRegistration& entry,const LungStatusPeriod& period,double score) {
    return entry.pediatric_at_listing || (period.renal_eligibility_confirmed && score>=25);
}
}
