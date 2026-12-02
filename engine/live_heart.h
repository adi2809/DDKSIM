#pragma once

#include "combined_kidneys.h"
#include <span>

struct HeartStatusPeriod {
    Time start, end, credited;
    int status;
    bool renal_eligibility_confirmed;
};

struct HeartRegistration {
    int profile, kidney_listing, recipient;
    std::vector<HeartStatusPeriod> periods;
    std::array<double,4> size_limits{};

    bool allows_donor_size(const Donor& donor) const {
        const auto [min_height,max_height,min_weight,max_weight]=size_limits;
        return (donor.height_cm<=0 || ((min_height<=0 || donor.height_cm>=min_height) &&
                                      (max_height<=0 || donor.height_cm<=max_height))) &&
            (donor.weight_kg<=0 || ((min_weight<=0 || donor.weight_kg>=min_weight) &&
                                   (max_weight<=0 || donor.weight_kg<=max_weight)));
    }

    const HeartStatusPeriod* active_period(Time now) const {
        auto next=std::upper_bound(periods.begin(),periods.end(),now,
            [](Time now,const HeartStatusPeriod& period) { return now<period.start; });
        return next!=periods.begin() && now<std::prev(next)->end ? &*std::prev(next) : nullptr;
    }
};

namespace heart_allocation {
struct Tier { double miles; unsigned statuses; };
constexpr unsigned status(int code) { return 1u<<code; }
constexpr double anywhere=std::numeric_limits<double>::infinity();

// Each entry represents adjacent primary and secondary blood-type rows.
constexpr std::array<Tier,34> adult_donor{{
    {500, status(1)|status(7)}, {500, status(2)}, {250, status(3)|status(8)}, {1000, status(1)|status(7)},
    {1000, status(2)}, {250, status(4)}, {500, status(3)|status(8)}, {250, status(5)},
    {1000, status(3)|status(8)}, {250, status(6)|status(9)}, {1500, status(1)|status(7)}, {1500, status(2)},
    {1500, status(3)|status(8)}, {500, status(4)}, {500, status(5)}, {500, status(6)|status(9)},
    {2500, status(1)|status(7)}, {2500, status(2)}, {2500, status(3)|status(8)}, {1000, status(4)},
    {1000, status(5)}, {1000, status(6)|status(9)}, {anywhere, status(1)|status(7)}, {anywhere, status(2)},
    {anywhere, status(3)|status(8)}, {1500, status(4)}, {1500, status(5)}, {1500, status(6)|status(9)},
    {2500, status(4)}, {2500, status(5)}, {2500, status(6)|status(9)}, {anywhere, status(4)},
    {anywhere, status(5)}, {anywhere, status(6)|status(9)},
}};
constexpr std::array<Tier,52> pediatric_donor{{
    {500, status(7)}, {250, status(1)}, {250, status(2)}, {500, status(8)},
    {500, status(1)}, {500, status(2)}, {250, status(3)}, {250, status(4)},
    {250, status(5)}, {500, status(3)}, {500, status(4)}, {500, status(5)},
    {250, status(9)}, {250, status(6)}, {1000, status(7)}, {1000, status(1)},
    {1000, status(2)}, {1000, status(8)}, {1000, status(3)}, {1000, status(4)},
    {1000, status(5)}, {500, status(9)}, {500, status(6)}, {1000, status(9)},
    {1000, status(6)}, {1500, status(7)}, {1500, status(1)}, {1500, status(2)},
    {1500, status(8)}, {1500, status(3)}, {1500, status(4)}, {1500, status(5)},
    {1500, status(9)}, {1500, status(6)}, {2500, status(7)}, {2500, status(1)},
    {2500, status(2)}, {2500, status(8)}, {2500, status(3)}, {2500, status(4)},
    {2500, status(5)}, {2500, status(9)}, {2500, status(6)}, {anywhere, status(7)},
    {anywhere, status(1)}, {anywhere, status(2)}, {anywhere, status(8)}, {anywhere, status(3)},
    {anywhere, status(4)}, {anywhere, status(5)}, {anywhere, status(9)}, {anywhere, status(6)},
}};

inline int priority(const Donor& donor,const Candidate& candidate,int code,double distance) {
    const auto source=abo_family(donor.abo), target=abo_family(candidate.abo);
    const bool secondary=source==0 && (target==1 || target==5);
    if (!(source==target || source==0 || target==5)) return 0;
    const std::span<const Tier> table=donor.age_months<18*12 ?
        std::span<const Tier>(pediatric_donor) : std::span<const Tier>(adult_donor);
    for (std::size_t row=0;row<table.size();++row)
        if (distance<=table[row].miles && (table[row].statuses&status(code)))
            return static_cast<int>(2*row+1+secondary);
    return 0;
}
}
