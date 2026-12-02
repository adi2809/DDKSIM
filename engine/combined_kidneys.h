#pragma once

#include "future_market.h"
#include <map>
#include <sstream>

enum class CompanionOrgan : unsigned char { none, heart, lung, liver, pancreas, heart_lung, heart_liver, lung_liver, heart_lung_liver };

inline double companion_distance(const Donor& donor,CompanionOrgan organ,Location center) {
    // Liver and pancreas have their own Alaska provisions in 9.11.C and 11.8.A.
    if (organ==CompanionOrgan::liver) return nautical_miles(donor.liver_allocation_origin(),center);
    if (organ==CompanionOrgan::pancreas) return nautical_miles(donor.allocation_origin(),center);
    return nautical_miles(donor.location,center);
}

inline int companion_recovery_bit(CompanionOrgan organ) {
    if (organ==CompanionOrgan::heart_lung) return 3;
    if (organ==CompanionOrgan::heart_liver) return 5;
    if (organ==CompanionOrgan::lung_liver) return 6;
    if (organ==CompanionOrgan::heart_lung_liver) return 7;
    return organ==CompanionOrgan::none ? 0 : 1<<(static_cast<int>(organ)-1);
}

inline const char* allocation_route(CompanionOrgan organ) {
    switch (organ) {
        case CompanionOrgan::heart: return "heart_kidney";
        case CompanionOrgan::lung: return "lung_kidney";
        case CompanionOrgan::liver: return "liver_kidney";
        case CompanionOrgan::pancreas: return "kidney_pancreas";
        case CompanionOrgan::heart_lung: return "heart_lung_kidney";
        case CompanionOrgan::heart_liver: return "heart_liver_kidney";
        case CompanionOrgan::lung_liver: return "lung_liver_kidney";
        case CompanionOrgan::heart_lung_liver: return "heart_lung_liver_kidney";
        case CompanionOrgan::none: return "kidney_alone";
    }
    throw std::logic_error("Unknown companion organ");
}

inline int abo_family(int type) {
    constexpr std::array family{0,1,1,1,4,5,5,5};
    return family[type];
}

inline bool pancreas_islet_first(const Donor& donor) {
    return donor.age_months>=51*12 || donor.bmi>30;
}

inline int kidney_pancreas_class(const Donor& donor,const Candidate& candidate,bool zero_abdr,double distance,
                                 bool isolated_pancreas=false,std::optional<double> reported_cpra=std::nullopt) {
    const int source=abo_family(donor.abo), recipient=abo_family(candidate.abo);
    const bool sensitized=reported_cpra.value_or(candidate.cpra)>=.8;
    const bool blood_match=source==recipient ||
        (source==0 ? isolated_pancreas || (zero_abdr && sensitized) : (source==1 || source==4) && recipient==5);
    if (!blood_match) return 0;
    if (distance<=250) return sensitized ? (zero_abdr ? 1 : 2) : 4;
    if (zero_abdr && sensitized) return 3;
    // Tables 11-5 and 11-6 share classes 1--4. For older or higher-BMI
    // donors, two islet classes precede the remaining kidney-pancreas classes.
    const int islets_first=pancreas_islet_first(donor) ? 2 : 0;
    return (sensitized ? 5 : 6)+islets_first;
}

inline int islet_class(const Donor& donor,const Candidate& candidate,double distance) {
    const int source=abo_family(donor.abo), recipient=abo_family(candidate.abo);
    if (!(source==0 || source==recipient || recipient==5)) return 0;
    return (pancreas_islet_first(donor) ? 5 : 7)+(distance>250);
}

inline double kidney_pancreas_points(Time waiting_seconds,double distance) {
    const double proximity=distance<=250 ? 2-2*distance/250.0 : std::max(0.,4-4*(distance-250)/2250.0);
    return proximity+std::max<Time>(0,waiting_seconds)/day/365.0;
}

struct CombinedOffer {
    int listing, center, side;
    CompanionOrgan organ;
    bool pediatric, renal_eligibility_confirmed;
    double priority, program_proceed, patient_accept;
    Time program_reply_after, patient_reply_after;
    bool liver_status_1a = false;
    bool continue_combined = false;
    int match_rank = 0;
    int isolated_registration = -1;
    int companion_registration = -1;
    int heart_classification = 0;
    bool liver_remainder = false;

    int priority_class(const Donor& donor,const Candidate& candidate,bool zero_abdr,double distance,
                       std::optional<double> reported_cpra=std::nullopt) const {
        switch (organ) {
            case CompanionOrgan::heart:
                return distance<=500 && (pediatric || (renal_eligibility_confirmed && priority>=1 && priority<=5));
            case CompanionOrgan::lung:
                // The 1 following 25 in the policy is a footnote marker.
                return pediatric || (renal_eligibility_confirmed && priority>=25);
            case CompanionOrgan::liver:
                if (pediatric || (renal_eligibility_confirmed &&
                    ((distance<=150 && priority>=15) || (distance<=500 && (priority>=29 || liver_status_1a)))))
                    return 1;
                return renal_eligibility_confirmed && continue_combined ? 2 : 0;
            case CompanionOrgan::pancreas: {
                const int classification=kidney_pancreas_class(donor,candidate,zero_abdr,distance,false,reported_cpra);
                return classification<=4 || continue_combined ? classification : 0;
            }
            case CompanionOrgan::heart_lung:
            case CompanionOrgan::heart_liver:
            case CompanionOrgan::lung_liver:
            case CompanionOrgan::heart_lung_liver:
            case CompanionOrgan::none: return 0;
        }
        return 0;
    }
};

struct KidneyPancreasRegistration {
    int listing;
    Time qualified_since;
};

struct IsolatedPancreasRegistration {
    int profile;
    bool islet;
    Time listed, active_from, inactive_from;
};

struct KidneyPancreasSettings {
    bool continue_combined;
    Time program_reply_after, patient_reply_after;
    double program_proceed, patient_accept;
    bool continue_original_on_joint_release = false;
};

inline auto read_combined_offers(const Path& path,std::size_t donors,std::size_t listings,
                                std::size_t centers,int restored) {
    std::map<int,std::vector<CombinedOffer>> by_donor;
    constexpr auto filename="combined_kidney_offers.tsv", legacy="thoracic_kidney_offers.tsv";
    const bool current=std::filesystem::exists(path/filename);
    if (!current && !std::filesystem::exists(path/legacy)) return by_donor;
    if (current && std::filesystem::exists(path/legacy))
        throw std::runtime_error("Supply one combined kidney offer schedule");
    auto file=read(path,current ? filename : legacy);
    for (std::string line;std::getline(file,line);) {
        std::istringstream row(line);
        int run;
        CombinedOffer offer{};
        std::string organ;
        if (!(row>>run>>offer.listing>>offer.center>>organ>>offer.side>>offer.pediatric>>offer.renal_eligibility_confirmed>>
              offer.priority>>offer.program_reply_after>>offer.patient_reply_after>>offer.program_proceed>>offer.patient_accept) ||
            run<restored || static_cast<std::size_t>(run)>=donors || offer.listing<0 ||
            static_cast<std::size_t>(offer.listing)>=listings || offer.center<0 ||
            static_cast<std::size_t>(offer.center)>=centers ||
            (organ!="heart" && organ!="lung" && organ!="liver" && organ!="pancreas") ||
            offer.side<0 || offer.side>1 || !std::isfinite(offer.priority) || offer.priority<0 ||
            (organ=="heart" && (offer.priority>6 || std::floor(offer.priority)!=offer.priority)) ||
            offer.program_reply_after<1 || offer.program_reply_after>hour ||
            offer.patient_reply_after<1 || offer.patient_reply_after>hour ||
            !std::isfinite(offer.program_proceed) || offer.program_proceed<0 || offer.program_proceed>1 ||
            !std::isfinite(offer.patient_accept) || offer.patient_accept<0 || offer.patient_accept>1)
            throw std::runtime_error("Invalid combined-kidney offer");
        if (organ=="liver" || organ=="pancreas") {
            if (!current || !(row>>offer.liver_status_1a>>offer.continue_combined) ||
                (organ=="pancreas" && (offer.pediatric || offer.renal_eligibility_confirmed ||
                                     offer.liver_status_1a || offer.priority!=0)))
                throw std::runtime_error("Invalid liver-kidney or kidney-pancreas offer");
        }
        std::string trailing;
        if (row>>trailing) throw std::runtime_error("Unexpected fields in combined-kidney offer");
        offer.organ=organ=="heart" ? CompanionOrgan::heart : organ=="lung" ? CompanionOrgan::lung :
                    organ=="liver" ? CompanionOrgan::liver : CompanionOrgan::pancreas;
        by_donor[run].push_back(offer);
    }
    return by_donor;
}
