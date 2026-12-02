#pragma once

enum class KidneyRescuePolicy {
    native, sequential, save_y1, save_y4, kdpi_routed,
    save_y4_early, save_y4_reuse, center_24, center_48, center_96, save_y8_early,
    save_y4_tail, center_24_tail, center_48_tail, center_96_tail
};

// SAVE Supplemental Table S2. The simulator holds KDPI on the 0–100 scale.
inline double save_cold_coefficient(double kdpi) {
    if (kdpi<=35) return -.60;
    if (kdpi<=45) return -.60-.02*(kdpi-35);
    if (kdpi<=65) return -.80;
    if (kdpi<=75) return -.80-.01*(kdpi-65);
    if (kdpi<=85) return -.90-.02*(kdpi-75);
    if (kdpi<=95) return -1.10;
    return -1.10-.18*(kdpi-95);
}

inline double save_cold_odds(double kdpi,Time decision,Time clamp) {
    return std::exp(save_cold_coefficient(kdpi)*(std::max<Time>(0,decision-clamp)/3600.));
}

struct RescueCalibration {
    static constexpr std::size_t bands=6, draws=128;
    struct Limit { int contacts; Time cold; };
    struct Decision {
        double intercept, dcd, distant, cold_slope, distant_cold_change;
        double market_offset, contact_scale;
    };
    std::array<Decision,bands> decisions;
    std::array<std::array<Limit,draws>,bands> limits;

    static std::size_t band(double kdpi) {
        constexpr std::array<int,bands-1> edges{35,55,75,85,95};
        return std::lower_bound(edges.begin(),edges.end(),kdpi)-edges.begin();
    }

    explicit RescueCalibration(const Path& folder) {
        auto model=read(folder,"rescue_acceptance.tsv");
        auto outreach=read(folder,"rescue_outreach.tsv");
        for (std::size_t k=0;k<bands;++k) {
            auto& d=decisions[k];
            for (double* coefficient:{&d.intercept,&d.dcd,&d.distant,&d.cold_slope,
                                      &d.distant_cold_change,&d.market_offset,&d.contact_scale})
                if (!(model>>*coefficient) || !std::isfinite(*coefficient))
                    throw std::runtime_error("Invalid rescue acceptance model");
            if (d.cold_slope>0 || d.cold_slope+d.distant_cold_change>1e-10 ||
                d.contact_scale<=0 || d.contact_scale>10)
                throw std::runtime_error("Invalid rescue acceptance clock or contact scale");
            for (auto& limit:limits[k]) {
                std::size_t recorded_band;
                if (!(outreach>>recorded_band>>limit.contacts>>limit.cold) || recorded_band!=k ||
                    limit.contacts<1 || limit.contacts>10000 || limit.cold<30*60 || limit.cold>96*3600)
                    throw std::runtime_error("Invalid rescue outreach limits");
            }
        }
        std::string extra;
        if (model>>extra || outreach>>extra)
            throw std::runtime_error("Unexpected rescue calibration rows");
    }

    Limit sample(double kdpi,std::uint64_t random) const {
        const auto k=band(kdpi);
        auto limit=limits[k][random%draws];
        limit.contacts=std::max(1,static_cast<int>(std::round(limit.contacts*decisions[k].contact_scale)));
        return limit;
    }

    double probability(const Donor& donor,double distance,Time time_since_clamp) const {
        const auto& d=decisions[band(donor.kdpi)];
        const bool far=distance>250;
        const double hours=std::max<Time>(0,time_since_clamp)/3600.;
        const double logit=d.intercept+d.market_offset+donor.dcd*d.dcd+far*d.distant
            +hours*(d.cold_slope+far*d.distant_cold_change);
        return 1/(1+std::exp(-logit));
    }
};

inline int rescue_center_limit(KidneyRescuePolicy policy) {
    switch (policy) {
        case KidneyRescuePolicy::center_24:
        case KidneyRescuePolicy::center_24_tail: return 24;
        case KidneyRescuePolicy::center_48:
        case KidneyRescuePolicy::center_48_tail: return 48;
        case KidneyRescuePolicy::center_96:
        case KidneyRescuePolicy::center_96_tail: return 96;
        default: return 0;
    }
}

inline bool rescue_tail_policy(KidneyRescuePolicy policy) {
    return policy==KidneyRescuePolicy::save_y4_tail ||
        policy==KidneyRescuePolicy::center_24_tail || policy==KidneyRescuePolicy::center_48_tail ||
        policy==KidneyRescuePolicy::center_96_tail;
}

constexpr double rescue_tail_expected_loss_limit=.01;
inline double rescue_tail_acceptance_upper(std::size_t remaining,double maximum_probability,
                                           double odds_multiplier,int open_sides) {
    const double probability = maximum_probability==1 ? 1. :
        maximum_probability*odds_multiplier/(1-maximum_probability+maximum_probability*odds_multiplier);
    // Use the healthier-side envelope for every open side. The decision
    // cannot observe the simulator's latent side difficulty.
    return open_sides*std::min(1.,remaining*probability);
}

struct SaveNonuse {
    struct Cell { int recovered=0, unused=0; };
    Cell cells[20][2][4]{};

    explicit SaveNonuse(const Path& folder) {
        auto source=read(folder,"save_nonuse.tsv");
        int kdpi,dcd,abo,recovered,unused;
        while (source>>kdpi>>dcd>>abo>>recovered>>unused) {
            if (kdpi<0 || kdpi>=20 || dcd<0 || dcd>1 || abo<0 || abo>3 ||
                recovered<=0 || unused<0 || unused>recovered || cells[kdpi][dcd][abo].recovered)
                throw std::runtime_error("Invalid SAVE historical nonuse cell");
            cells[kdpi][dcd][abo]={recovered,unused};
        }
        if (!source.eof()) throw std::runtime_error("Malformed SAVE historical nonuse table");
    }

    const Cell& lookup(const Donor& donor) const {
        const int abo=donor.abo==0 ? 0 : donor.abo<4 ? 1 : donor.abo==4 ? 2 : 3;
        const int band=std::clamp(static_cast<int>(std::ceil(donor.kdpi/5))-1,0,19);
        const auto& cell=cells[band][donor.dcd][abo];
        if (!cell.recovered) throw std::runtime_error("Missing historical SAVE nonuse for a donor stratum");
        return cell;
    }
};

struct SaveThreshold {
    int rank=0, batch=0;
};

inline SaveThreshold save_threshold(SaveNonuse::Cell cell,int ranks,int multiplier) {
    // Exact guard for the 0.75 threshold and nearest-integer candidate count.
    const auto numerator=std::max(0,3*cell.recovered-4*cell.unused);
    const auto denominator=4*cell.recovered;
    return {static_cast<int>((static_cast<std::int64_t>(numerator)*ranks+denominator-1)/denominator),
            std::max(1,(200*multiplier*cell.unused+cell.recovered)/(2*cell.recovered))};
}

struct RescueReply {
    int position;
    int accept_mask=-1;
};

struct KidneyRescue {
    SaveThreshold save;
    bool routed=false, exhausted=false, early=false;
    bool early_save=false, reuse_centers=false;
    double tail_maximum_primary=-1, tail_bound=-1;
    int fixed_centers=0;
    int contact_budget=std::numeric_limits<int>::max();
    int waves=0, initial_reviews=0, rescue_contacts=0, rescue_max_centers=0, rescue_max_candidates=0;
    int work_started=0, work_queued=0, missed_reviews=0, started_reviews=0;
    int unavailable_at_reply=0, max_per_center=0;
    int first_rank=-1;
    Time queue_seconds=0, first_rescue=-1, opened=0, deadline=-1;
    std::size_t next_reply=0;
    std::vector<RescueReply> replies;
    std::vector<std::vector<int>> jobs;
};
