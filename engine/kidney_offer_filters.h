#pragma once

#include "future_market.h"

enum OfferFilterExclusion : unsigned char {
    filter_high_cpra=1, filter_zero_abdr=2, filter_urgent=4, filter_minor=8
};

struct DocumentedOfferFilter {
    Time active_from{}, active_until{};
    unsigned int candidate_exclusions{};
    double kdpi_above{}, distance_above{}, donor_age_above{}, weight_above{}, weight_below{};
    double peak_creatinine_above{}, cold_hours_above{};
    int dcd{}, diabetes{}, hypertension{};

    bool applies(const Donor& donor,double distance,Time now,Time clamp,unsigned char candidate) const {
        if (now<active_from || now>=active_until || (candidate&candidate_exclusions)) return false;
        if (kdpi_above>=0 && donor.kdpi<=kdpi_above) return false;
        if (distance_above>=0 && distance<=distance_above) return false;
        if (donor_age_above>=0 && donor.age_months<=12*donor_age_above) return false;
        if (weight_above>=0 && donor.weight_kg<=weight_above) return false;
        if (weight_below>=0 && (donor.weight_kg<=0 || donor.weight_kg>=weight_below)) return false;
        if (peak_creatinine_above>=0 && donor.peak_creat<=peak_creatinine_above) return false;
        if (cold_hours_above>=0 && (now<clamp || now-clamp<=cold_hours_above*hour)) return false;
        if (dcd!=-1 && dcd!=donor.dcd) return false;
        if (diabetes==1 && !donor.marks[5]) return false;
        return hypertension!=1 || donor.marks[6];
    }
};

inline auto read_documented_offer_filters(const Path& directory,std::size_t programs) {
    std::vector<std::optional<std::vector<DocumentedOfferFilter>>> filters;
    constexpr auto filename="kidney_offer_filter_rules.tsv";
    if (!std::filesystem::exists(directory/filename)) return filters;
    auto input=read(directory,filename);
    filters.resize(programs);
    std::size_t program, count;
    while (input>>program) {
        if (!(input>>count) || program>=programs || filters[program] || count>10000)
            throw std::runtime_error("Invalid documented kidney offer-filter program");
        auto& rules=filters[program].emplace();
        for (std::size_t i=0;i<count;++i) {
            DocumentedOfferFilter rule;
            if (!(input>>rule.active_from>>rule.active_until>>rule.candidate_exclusions>>rule.kdpi_above>>
                    rule.distance_above>>rule.donor_age_above>>rule.weight_above>>rule.weight_below>>
                    rule.peak_creatinine_above>>rule.cold_hours_above>>rule.dcd>>rule.diabetes>>rule.hypertension) ||
                rule.active_from<0 || rule.active_until<=rule.active_from || rule.candidate_exclusions>15 ||
                rule.dcd< -1 || rule.dcd>1 || (rule.diabetes!= -1 && rule.diabetes!=1) ||
                (rule.hypertension!= -1 && rule.hypertension!=1))
                throw std::runtime_error("Invalid documented kidney offer filter");
            bool has_condition=rule.dcd>=0 || rule.diabetes>=0 || rule.hypertension>=0;
            for (double value:{rule.kdpi_above,rule.distance_above,rule.donor_age_above,rule.weight_above,
                               rule.weight_below,rule.peak_creatinine_above,rule.cold_hours_above}) {
                if (!std::isfinite(value) || (value!= -1 && value<0))
                    throw std::runtime_error("Invalid documented kidney offer-filter threshold");
                has_condition=has_condition || value>=0;
            }
            if (!has_condition) throw std::runtime_error("A kidney offer filter needs a donor condition");
            rules.push_back(rule);
        }
    }
    if (!input.eof()) throw std::runtime_error("Malformed documented kidney offer filters");
    return filters;
}
