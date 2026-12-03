#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <string>
#include <tuple>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <cerrno>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <system_error>
#include <unistd.h>
#endif

using Time = std::int64_t;
using Path = std::filesystem::path;
constexpr int hour = 3600, day = 24*hour, samples = 128;
constexpr int max_market_days = 1825;
using ReplyDelays = std::array<std::array<int,2>,samples>;
constexpr std::array reply_rank_bounds{1,5,30,100,500,1000};
inline std::size_t reply_rank_group(int rank) {
    return std::lower_bound(reply_rank_bounds.begin(),reply_rank_bounds.end(),rank)-reply_rank_bounds.begin();
}
constexpr std::array<std::string_view,8> blood{"O","A","A1","A2","B","AB","A1B","A2B"};

inline std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
inline double draw(std::uint64_t key) { return (mix(key) >> 11) * 0x1.0p-53; }

inline std::ifstream read(const Path& root, const char* name) {
    std::ifstream stream(root/name);
    if (!stream) throw std::runtime_error(std::string("Cannot open ") + name);
    return stream;
}

struct Location {
    double lon, lat;
    bool operator==(const Location&) const = default;
};
// FAA airport reference point for Seattle–Tacoma International Airport.
inline constexpr Location sea_tac_match_origin{-122.3117777778,47.4498888889};

inline double nautical_miles(Location a, Location b) {
    constexpr double rad = 3.141592/180;
    const double la = a.lat*rad, lb = b.lat*rad;
    const double p = std::sin((la-lb)/2), q = std::sin((a.lon-b.lon)*rad/2);
    const double hav = std::clamp(p*p + std::cos(la)*std::cos(lb)*q*q, 0.0, 1.0);
    return 2*3435.265*std::asin(std::sqrt(hav));
}

struct PostAcceptanceDelay { Time to_check_in, after_check_in; };

class PostAcceptanceClock {
    static constexpr std::array distance_edges{50,250,500};
    static constexpr std::array<Time,4> ages{0,3*hour,9*hour,18*hour};
    static constexpr std::size_t phases=ages.size();
    struct Milestones { Time check_in, surgery_ready; };
    std::vector<Milestones> clocks;
public:
    explicit PostAcceptanceClock(const Path& root) {
        const char* name="post_acceptance_clock.tsv";
        if (!std::filesystem::exists(root/name)) return;
        auto input=read(root,name);
        for (std::size_t band=0;band<=distance_edges.size();++band) {
            for (std::size_t phase=0;phase<phases;++phase) {
                for (int i=0;i<samples;++i) {
                    std::size_t group, marked_phase;
                    PostAcceptanceDelay delay{};
                    if (!(input>>group>>marked_phase>>delay.to_check_in>>delay.after_check_in) ||
                        group!=band || marked_phase!=phase || delay.to_check_in<0 || delay.to_check_in>72*hour ||
                        delay.after_check_in<=0 || delay.after_check_in>48*hour)
                        throw std::runtime_error("Invalid kidney post-acceptance timing table");
                    // Keep the same draw across age groups. Absolute clock times
                    // must advance or hold when departure moves later.
                    Time check_in=ages[phase]+delay.to_check_in;
                    Time surgery_ready=check_in+delay.after_check_in;
                    if (phase>0) {
                        const auto& earlier=clocks[clocks.size()-samples];
                        check_in=std::max(check_in,earlier.check_in);
                        surgery_ready=std::max(check_in+delay.after_check_in,earlier.surgery_ready);
                    }
                    clocks.push_back({check_in,surgery_ready});
                }
            }
        }
        if (!(input>>std::ws).eof()) throw std::runtime_error("Extra kidney post-acceptance timing rows");
    }
    bool active() const { return !clocks.empty(); }
    PostAcceptanceDelay sample(int distance,Time departure_age,std::uint64_t random) const {
        auto band=std::lower_bound(distance_edges.begin(),distance_edges.end(),distance)-distance_edges.begin();
        const auto age=std::clamp(departure_age,ages.front(),ages.back());
        const auto phase=std::lower_bound(ages.begin(),ages.end(),age)-ages.begin();
        const auto index=(phases*band+phase)*samples+mix(random)%samples;
        auto clock=clocks[index];
        if (phase>0 && age<ages[phase]) {
            const auto& earlier=clocks[index-samples];
            const auto offset=age-ages[phase-1];
            const auto span=ages[phase]-ages[phase-1];
            clock.check_in=earlier.check_in+(clock.check_in-earlier.check_in)*offset/span;
            clock.surgery_ready=earlier.surgery_ready+(clock.surgery_ready-earlier.surgery_ready)*offset/span;
        }
        return {clock.check_in-age,clock.surgery_ready-clock.check_in};
    }
};

struct Candidate {
    int source_person, center, opo, abo;
    double age;
    int age_band;
    double cpra;
    double cpra_score;
    double epts;
    bool prior, urgent;
    double urgent_days;
    bool prior_liver, starts_active;
    Time source_listing, qual_prior, tie_prior;
    Location location;
    std::array<double,14> screen;
    std::array<bool,11> consent;
    std::uint16_t tier_key;
    std::optional<bool> high_kdpi_consent;
    bool accepts_both_kidneys = false;
};
struct Donor {
    Time source_arrival;
    int sides, abo;
    double kdpi;
    bool dcd;
    int opo;
    Location location;
    double age_months, peak_creat, final_creat, bmi, warm_time;
    std::array<bool,7> marks;
    bool alaska_recovery = false;
    double weight_kg = 0;
    std::optional<Location> kidney_match_origin;
    double height_cm = 0;

    Location allocation_origin() const {
        return kidney_match_origin.value_or(alaska_recovery ? sea_tac_match_origin : location);
    }

    Location liver_allocation_origin() const {
        return alaska_recovery ? sea_tac_match_origin : location;
    }
};
struct Prob { double provisional, primary_yes; };
// KDPI bands used by the decision and utilization tables.
inline int kdpi_group(double kdpi) {
    constexpr std::array edges{20,50,85};
    return static_cast<int>(std::lower_bound(edges.begin(),edges.end(),kdpi)-edges.begin());
}

struct MatchFields {
    double kdpi, cand_don_distance, effective_cpra, age_at_listing, EPTS_pct;
    bool zero_mismatch, prior_donor, is_med_urgent, prior_liver_recip;
    std::string_view abo_compat, don_abo, cand_abo, one_or_both_kidneys;
    bool under_18_at_match;
};
struct Tier { int number; bool urgency_sort; };
#include "kidney_kas250_tiers.h"

inline double cpra_points(double cpra) {
    constexpr std::array edges{.195,.295,.395,.495,.595,.695,.745,.795,.845,.895,.945,.955,.965,.975,.985,.995};
    constexpr std::array points{0.,.08,.21,.34,.48,.81,1.09,1.58,2.46,4.05,6.71,10.82,12.17,17.3,24.4,50.09,202.1};
    return points[std::upper_bound(edges.begin(), edges.end(), cpra)-edges.begin()];
}

#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
// The policy generator enables this for predicates that are constant within
// these ranges. Populate the table by executing the original policy rules.
class KidneyTierLookup {
    static constexpr std::array cpra_bounds{.205,.795,.975,.985,.995};
    static constexpr std::array cpra_representatives{0.,.205,.795,.975,.985,.995};
    static constexpr std::array kdpi_representatives{20.,21.,35.,86.};
    static constexpr int candidate_flags=64, donor_flags=8;
    static constexpr int match_age_bit=32;
    static constexpr int candidate_states=blood.size()*cpra_representatives.size()*candidate_flags;
    std::array<std::uint8_t,kdpi_representatives.size()*blood.size()*donor_flags*candidate_states> tiers{};

public:
    static constexpr std::uint16_t invalid_candidate_key=65535;
    static constexpr std::size_t invalid_donor_key=kdpi_representatives.size()*blood.size()*donor_flags*candidate_states;

    KidneyTierLookup() {
        for (std::size_t i=0;i<tiers.size();++i) {
            auto candidate_context=i%candidate_states, donor_context=i/candidate_states;
            auto profile=candidate_context/candidate_flags, flags=candidate_context%candidate_flags;
            auto donor_abo=(donor_context/donor_flags)%blood.size(), kdpi_group=donor_context/donor_flags/blood.size();
            auto context=donor_context%donor_flags;
            MatchFields representative{
                kdpi_representatives[kdpi_group],context&4 ? 251.:250.,cpra_representatives[profile%cpra_representatives.size()],
                flags&16 ? 17.:18.,flags&8 ? .2:1.,static_cast<bool>(context&2),static_cast<bool>(flags&4),
                static_cast<bool>(flags&2),static_cast<bool>(flags&1),context&1 ? "P":"I",blood[donor_abo],
                blood[profile/cpra_representatives.size()],"one",static_cast<bool>(flags&match_age_bit)};
            auto tier=kidney_tier(representative);
            tiers[i]=static_cast<std::uint8_t>(tier.number | (tier.urgency_sort ? 128:0));
        }
    }

    static std::uint16_t candidate_key(const Candidate& c, double cpra_value) {
        if (std::isnan(cpra_value) || std::isnan(c.age) || std::isnan(c.epts)) return invalid_candidate_key;
        auto cpra=std::upper_bound(cpra_bounds.begin(),cpra_bounds.end(),cpra_value)-cpra_bounds.begin();
        int flags=16*(c.age<18)+8*(c.epts<=.2)+4*c.prior+2*c.urgent+c.prior_liver;
        return static_cast<std::uint16_t>((c.abo*cpra_representatives.size()+cpra)*candidate_flags+flags);
    }

    static std::uint16_t candidate_key(const Candidate& c) { return candidate_key(c,c.cpra); }

    static std::size_t donor_key(const Donor& donor) {
        if (std::isnan(donor.kdpi)) return invalid_donor_key;
        int quality=donor.kdpi<=20 ? 0 : donor.kdpi<35 ? 1 : donor.kdpi<=85 ? 2 : 3;
        return (quality*blood.size()+donor.abo)*donor_flags*candidate_states;
    }

    Tier find(std::size_t donor_key, const Candidate& candidate, double distance, bool zero, char matched,
              bool under_18_at_match, std::optional<bool> top_epts=std::nullopt, std::optional<bool> urgent=std::nullopt,
              bool safety_net_changed=false, bool prior_donation_changed=false, bool registration_age_changed=false,
              std::optional<std::uint16_t> documented_key=std::nullopt) const {
        auto context=4*(distance>250)+2*zero+(matched=='P');
        auto key=documented_key.value_or(candidate.tier_key);
        if (under_18_at_match) key|=match_age_bit;
        if (top_epts) key=static_cast<std::uint16_t>((key&~8)|(*top_epts ? 8 : 0));
        if (urgent && *urgent!=candidate.urgent) key^=2;
        if (prior_donation_changed) key^=4;
        if (registration_age_changed) key^=16;
        key^=static_cast<std::uint16_t>(safety_net_changed);
        auto value=tiers[donor_key+context*candidate_states+key];
        return {value&127,static_cast<bool>(value&128)};
    }
};
#endif

class AntigenIndex {
#if defined(__unix__) || defined(__APPLE__)
    void* mapped{};
    std::size_t mapped_size{};
#else
    std::vector<std::uint8_t> bytes;
#endif

public:
    AntigenIndex() = default;
    AntigenIndex(const AntigenIndex&) = delete;
    AntigenIndex& operator=(const AntigenIndex&) = delete;

    ~AntigenIndex() {
#if defined(__unix__) || defined(__APPLE__)
        if (mapped_size) ::munmap(mapped,mapped_size);
#endif
    }

    void load(const Path& path, std::size_t donors, std::size_t candidates) {
        const char* mismatch = "Antigen index size does not match the donor and candidate library";
        if (!donors || !candidates || donors>std::numeric_limits<std::size_t>::max()/candidates)
            throw std::runtime_error(mismatch);
        const std::size_t size=donors*candidates;
#if defined(__unix__) || defined(__APPLE__)
        const int fd=::open(path.c_str(),O_RDONLY | O_CLOEXEC | O_NONBLOCK);
        if (fd<0) throw std::system_error(errno,std::generic_category(),"Could not open antigen index");
        struct stat info{};
        if (::fstat(fd,&info)!=0 || !S_ISREG(info.st_mode) || static_cast<std::uintmax_t>(info.st_size)!=size) {
            ::close(fd);
            throw std::runtime_error(mismatch);
        }
        void* address=::mmap(nullptr,size,PROT_READ,MAP_SHARED,fd,0);
        const int error=errno;
        ::close(fd);
        if (address==MAP_FAILED)
            throw std::system_error(error,std::generic_category(),"Could not map antigen index");
        if (mapped_size) ::munmap(mapped,mapped_size);
        mapped=address;
        mapped_size=size;
#else
        if (size>static_cast<std::size_t>(std::numeric_limits<std::streamsize>::max()))
            throw std::runtime_error(mismatch);
        bytes.resize(size);
        std::ifstream flags(path,std::ios::binary);
        if (!flags.read(reinterpret_cast<char*>(bytes.data()),static_cast<std::streamsize>(size)) ||
            flags.peek()!=std::char_traits<char>::eof()) throw std::runtime_error(mismatch);
#endif
    }

    const std::uint8_t* data() const {
#if defined(__unix__) || defined(__APPLE__)
        return static_cast<const std::uint8_t*>(mapped);
#else
        return bytes.data();
#endif
    }
};

struct Library {
    std::vector<Candidate> candidates;
    std::vector<Donor> donors;
    std::vector<Location> center_location;
    std::vector<bool> center_varies;
    std::vector<bool> center_has_location;
    std::vector<int> center_organizations;
    AntigenIndex antigen;
    std::size_t antigen_columns = 0;
    std::vector<int> program_reassigned_antigen_sources;
    char abo[8][8][2]{};
    std::array<std::array<double,3>,4> exit_rates{};
    std::array<double,2> switch_rates{};
    std::array<double,4> first_activation_rates{};
    Prob decisions[7][4][2][2]{};
    using DifficultyTable = double[2][4][2][2];
    DifficultyTable prepared_difficulty{}, fitted_difficulty{}, companion_difficulty[2]{};
    bool has_fitted_difficulty = false;
    bool has_companion_difficulty = false;
    ReplyDelays reply{};
    int clamp_gap[samples]{}, transplant_delay[samples]{};
    double range_rate = 0, release_rate = 0;

    int assign_program(int source,int center,int opo,Location location) {
        auto assigned=candidates[source];
        assigned.center=center;
        assigned.opo=opo;
        assigned.location=location;
        const int profile=static_cast<int>(candidates.size());
        candidates.push_back(assigned);
        const auto index=static_cast<std::size_t>(source);
        const int antigen_source=index<antigen_columns ? source : program_reassigned_antigen_sources[index-antigen_columns];
        program_reassigned_antigen_sources.push_back(antigen_source);
        return profile;
    }

    explicit Library(const Path& root,const Path& difficulty_root = {}) {
        auto people = read(root, "candidates.tsv");
        Candidate c{};
        // The May 2024 policy removed the approval form. Older profile tables
        // still carry that column, so consume it without using it to rank.
        bool legacy_cpra_approval;
        while (people >> c.source_person >> c.center >> c.opo >> c.abo >> c.age >> c.age_band >>
               c.cpra >> legacy_cpra_approval >> c.epts >> c.prior >> c.urgent >> c.urgent_days >>
               c.prior_liver >> c.starts_active >> c.source_listing >> c.qual_prior >> c.tie_prior >>
               c.location.lon >> c.location.lat) {
            for (auto& x : c.screen) people >> x;
            for (auto& x : c.consent) people >> x;
            if (!people || c.abo < 0 || c.abo >= 8 || c.age_band < 0 || c.age_band >= 4 || c.center < 0)
                throw std::runtime_error("Malformed candidate template");
#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
            c.tier_key=KidneyTierLookup::candidate_key(c);
#endif
            c.cpra_score=cpra_points(c.cpra);
            candidates.push_back(c);
        }
        if (std::filesystem::exists(root/"prepared_medical_urgency.tsv")) {
            auto times=read(root,"prepared_medical_urgency.tsv");
            int profile, previous=-1;
            Time accrued;
            while (times>>profile) {
                if (!(times>>accrued) || profile<=previous || static_cast<std::size_t>(profile)>=candidates.size() ||
                    !candidates[profile].urgent || !candidates[profile].starts_active || accrued<0 ||
                    accrued>120LL*366*day)
                    throw std::runtime_error("Invalid prepared medical urgency times");
                candidates[profile].urgent_days=static_cast<double>(accrued)/day;
                previous=profile;
            }
            if (!times.eof()) throw std::runtime_error("Malformed prepared medical urgency times");
        }
        if (std::filesystem::exists(root/"high_kdpi_consent.tsv")) {
            auto consents=read(root,"high_kdpi_consent.tsv");
            int profile,previous=-1,consent;
            while (consents>>profile) {
                if (!(consents>>consent) || profile<=previous || static_cast<std::size_t>(profile)>=candidates.size() ||
                    (consent!=0 && consent!=1))
                    throw std::runtime_error("Invalid documented high-KDPI consent");
                candidates[profile].high_kdpi_consent=consent!=0;
                previous=profile;
            }
            if (!consents.eof()) throw std::runtime_error("Malformed high-KDPI consent table");
        }
        auto supply = read(root, "donors.tsv");
        Donor d{};
        while (supply >> d.source_arrival >> d.sides >> d.abo >> d.kdpi >> d.dcd >> d.opo >>
               d.location.lon >> d.location.lat >> d.age_months >> d.peak_creat >> d.final_creat >>
               d.bmi >> d.warm_time) {
            for (auto& x : d.marks) supply >> x;
            if (!supply || d.abo < 0 || d.abo >= 8 || d.sides < 1 || d.sides > 3)
                throw std::runtime_error("Malformed donor template");
            donors.push_back(d);
        }
        if (!people.eof() || !supply.eof() || donors.empty() || candidates.empty())
            throw std::runtime_error("Missing or malformed templates");
        if (std::filesystem::exists(root/"paired_kidney_acceptance.tsv")) {
            auto willing=read(root,"paired_kidney_acceptance.tsv");
            int profile, previous=-1;
            while (willing>>profile) {
                if (profile<=previous || static_cast<std::size_t>(profile)>=candidates.size())
                    throw std::runtime_error("Invalid paired-kidney acceptance profile");
                candidates[profile].accepts_both_kidneys=true;
                previous=profile;
            }
            if (!willing.eof()) throw std::runtime_error("Malformed paired-kidney acceptance table");
        }
        if (std::filesystem::exists(root/"donor_weights.tsv")) {
            auto weights=read(root,"donor_weights.tsv");
            int profile, previous=-1;
            double kg;
            while (weights>>profile) {
                if (!(weights>>kg) || profile<=previous || static_cast<std::size_t>(profile)>=donors.size() ||
                    !std::isfinite(kg) || kg<=0)
                    throw std::runtime_error("Invalid donor weight");
                donors[profile].weight_kg=kg;
                previous=profile;
            }
            if (!weights.eof()) throw std::runtime_error("Malformed donor weights table");
        }
        if (std::filesystem::exists(root/"donor_heights.tsv")) {
            auto heights=read(root,"donor_heights.tsv");
            int profile,previous=-1;
            double cm;
            while (heights>>profile) {
                if (!(heights>>cm) || profile<=previous || static_cast<std::size_t>(profile)>=donors.size() ||
                    !std::isfinite(cm) || cm<=0 || cm>300)
                    throw std::runtime_error("Invalid donor height");
                donors[profile].height_cm=cm;
                previous=profile;
            }
            if (!heights.eof()) throw std::runtime_error("Malformed donor heights table");
        }
        if (std::filesystem::exists(root/"alaska_donor_profiles.tsv")) {
            auto alaska = read(root,"alaska_donor_profiles.tsv");
            int profile, previous=-1;
            while (alaska>>profile) {
                if (profile<=previous || static_cast<std::size_t>(profile)>=donors.size())
                    throw std::runtime_error("Invalid Alaska recovery donor profile");
                donors[profile].alaska_recovery=true;
                previous=profile;
            }
            if (!alaska.eof()) throw std::runtime_error("Malformed Alaska recovery donor profile table");
        }
        antigen_columns=candidates.size();
        std::size_t ncenters = 0;
        for (const auto& candidate : candidates)
            ncenters = std::max(ncenters, static_cast<std::size_t>(candidate.center+1));
        if (std::filesystem::exists(root/"program_reassigned_profiles.tsv")) {
            auto aliases=read(root,"program_reassigned_profiles.tsv");
            int source,hospital;
            while (aliases>>source) {
                if (!(aliases>>hospital) || source<0 || hospital<0 ||
                    static_cast<std::size_t>(source)>=antigen_columns || static_cast<std::size_t>(hospital)>=antigen_columns)
                    throw std::runtime_error("Invalid program reassignment profile");
                const auto& location=candidates[hospital];
                assign_program(source,location.center,location.opo,location.location);
            }
            if (!aliases.eof()) throw std::runtime_error("Malformed program reassignment profiles");
        }
        std::vector<Location> additional_locations;
        if (std::filesystem::exists(root/"additional_program_locations.tsv")) {
            auto source=read(root,"additional_program_locations.tsv");
            Location location{};
            while (source>>location.lon) {
                if (!(source>>location.lat) || !std::isfinite(location.lon) || !std::isfinite(location.lat) ||
                    std::abs(location.lon)>180 || std::abs(location.lat)>90)
                    throw std::runtime_error("Invalid additional program coordinates");
                additional_locations.push_back(location);
            }
            if (!source.eof()) throw std::runtime_error("Malformed additional program locations");
        }
        if (std::filesystem::exists(root/"program_reassigned_centers.tsv")) {
            auto aliases=read(root,"program_reassigned_centers.tsv");
            int source,center;
            while (aliases>>source) {
                if (!(aliases>>center) || source<0 || static_cast<std::size_t>(source)>=antigen_columns || center<0 ||
                    static_cast<std::size_t>(center)<ncenters || static_cast<std::size_t>(center)-ncenters>=additional_locations.size())
                    throw std::runtime_error("Invalid additional program reassignment");
                assign_program(source,center,candidates[source].opo,additional_locations[static_cast<std::size_t>(center)-ncenters]);
            }
            if (!aliases.eof()) throw std::runtime_error("Malformed additional program reassignments");
        }
        if (std::filesystem::exists(root/"registration_profile_clones.tsv")) {
            auto clones=read(root,"registration_profile_clones.tsv");
            const auto profile_count=candidates.size();
            for (int source;clones>>source;) {
                if (source<0 || static_cast<std::size_t>(source)>=profile_count)
                    throw std::runtime_error("Invalid registration profile clone");
                const auto& profile=candidates[source];
                assign_program(source,profile.center,profile.opo,profile.location);
            }
            if (!clones.eof()) throw std::runtime_error("Malformed registration profile clones");
        }
        ncenters+=additional_locations.size();
        center_location.resize(ncenters);
        std::copy(additional_locations.begin(),additional_locations.end(),center_location.end()-additional_locations.size());
        center_varies.resize(ncenters);
        center_organizations.assign(ncenters,-1);
        center_has_location.resize(ncenters);
        for (const auto& candidate : candidates) {
            auto at = candidate.center;
            if (!center_has_location[at]) {
                center_location[at] = candidate.location;
                center_organizations[at]=candidate.opo;
            } else {
                if (!(center_location[at] == candidate.location)) center_varies[at] = true;
                if (center_organizations[at]!=candidate.opo) center_organizations[at]=-1;
            }
            center_has_location[at] = true;
        }
        std::fill(center_has_location.end()-additional_locations.size(),center_has_location.end(),true);
        auto abo_file = read(root, "abo.tsv");
        for (int i = 0; i < 128; ++i) {
            int a,b,m; char value;
            if (!(abo_file >> a >> b >> m >> value) || a < 0 || a >= 8 || b < 0 || b >= 8 ||
                m < 0 || m > 1 || abo[a][b][m] || (value!='I' && value!='P' && value!='X'))
                throw std::runtime_error("Malformed ABO lookup");
            abo[a][b][m] = value;
        }
        auto exits = read(root, "exit_rates.tsv");
        for (int i = 0; i < 4; ++i) {
            int group;
            if (!(exits >> group) || group != i) throw std::runtime_error("Malformed exit rates");
            for (double& p : exit_rates[i]) if (!(exits >> p) || p < 0 || p > 1)
                throw std::runtime_error("Malformed exit probability");
        }
        auto switches = read(root, "switch_rates.tsv");
        for (auto& p : switch_rates) if (!(switches >> p) || p < 0 || p > 1)
            throw std::runtime_error("Malformed status rates");
        auto first_activation = read(root, "first_activation_rates.tsv");
        for (auto& p : first_activation_rates) if (!(first_activation >> p) || p < 0 || !std::isfinite(p))
            throw std::runtime_error("Malformed initial activation rates");
        auto response = read(root, "decisions.tsv");
        for (int rank=0; rank<7; ++rank)
            for (int kdpi=0; kdpi<4; ++kdpi)
                for (int dcd=0; dcd<2; ++dcd)
                    for (int far=0; far<2; ++far) {
                        int r,k,d,f;
                        auto& cell = decisions[rank][kdpi][dcd][far];
                        if (!(response >> r >> k >> d >> f >> cell.provisional >> cell.primary_yes) ||
                            r!=rank || k!=kdpi || d!=dcd || f!=far || cell.provisional<0 ||
                            cell.provisional>1 || cell.primary_yes<0 || cell.primary_yes>1)
                            throw std::runtime_error("Malformed decision table");
                    }
        auto delays = read(root, "reply_seconds.tsv");
        auto clamps = read(root, "clamp_seconds.tsv");
        auto transplant = read(root, "transplant_seconds.tsv");
        for (int i=0; i<samples; ++i) {
            if (!(delays >> reply[i][0] >> reply[i][1]) || reply[i][0]<0 || reply[i][1]<0 ||
                !(clamps >> clamp_gap[i]) || !(transplant >> transplant_delay[i]) || transplant_delay[i]<1)
                throw std::runtime_error("Malformed delay samples");
        }
        auto shared = read(root, "range_and_release.tsv");
        if (!(shared >> range_rate >> release_rate) || range_rate<0 || range_rate>1 ||
            release_rate<0 || release_rate>1)
            throw std::runtime_error("Malformed shared response rates");
        auto prepared_kidneys=read(root,"kidney_difficulty.tsv");
        read_difficulty(prepared_kidneys,prepared_difficulty);
        if (!(prepared_kidneys>>std::ws).eof())
            throw std::runtime_error("Unexpected rows in prepared donor difficulty table");
        if (!difficulty_root.empty()) {
            auto fitted_kidneys=read(difficulty_root,"kidney_difficulty.tsv");
            read_difficulty(fitted_kidneys,fitted_difficulty);
            has_fitted_difficulty=true;
            if (!(fitted_kidneys>>std::ws).eof()) {
                for (int group=0;group<2;++group) {
                    std::string field;
                    int recorded_group;
                    if (!(fitted_kidneys>>field>>recorded_group) || field!="companion_recovery" || recorded_group!=group)
                        throw std::runtime_error("Malformed companion donor difficulty table");
                    read_difficulty(fitted_kidneys,companion_difficulty[group]);
                }
                if (!(fitted_kidneys>>std::ws).eof())
                    throw std::runtime_error("Unexpected rows in donor difficulty table");
                has_companion_difficulty=true;
            }
        }
        antigen.load(root/"antigens.bin",donors.size(),antigen_columns);
    }

    const std::uint8_t* antigen_row(int donor_profile) const {
        return antigen.data()+donor_profile*antigen_columns;
    }

    std::uint8_t antigen_at(const std::uint8_t* row,int profile) const {
        const auto index=static_cast<std::size_t>(profile);
        return row[index<antigen_columns ? index : program_reassigned_antigen_sources[index-antigen_columns]];
    }

    static void read_difficulty(std::istream& kidneys,DifficultyTable& table) {
        for (int n=0;n<2;++n)
            for (int k=0;k<4;++k)
                for (int d=0;d<2;++d) {
                    int size,kdpi,dcd;
                    auto& p=table[n][k][d];
                    if (!(kidneys>>size>>kdpi>>dcd>>p[0]>>p[1]) || size!=n || kdpi!=k || dcd!=d ||
                        !std::isfinite(p[0]) || !std::isfinite(p[1]) || p[0]<0 || p[1]<0 ||
                        p[0]+p[1]>1.00000001 || (n==0 && p[1]!=0))
                        throw std::runtime_error("Malformed donor difficulty table");
                }
    }

    const DifficultyTable& kidney_difficulty(bool use_prepared,int companion_recovery) const {
        if (use_prepared || !has_fitted_difficulty) return prepared_difficulty;
        if (has_companion_difficulty && companion_recovery>=0) return companion_difficulty[companion_recovery>0];
        return fitted_difficulty;
    }

    Prob probability(const Donor& d, int rank, double distance) const {
        return decisions[reply_rank_group(rank)][kdpi_group(d.kdpi)][d.dcd][distance>250];
    }
};


inline bool below(double x, double bound) { return x>=0 && bound>=0 && x<bound; }
inline bool above(double x, double bound) { return x>=0 && bound>=0 && x>bound; }

inline bool non_a1_subtype(int abo) { return abo==3 || abo==7; }

inline constexpr std::size_t hiv_donor_marker=4;
inline bool hiv_consent_ineligible(const Candidate& c,const Donor& d) {
    return d.marks[hiv_donor_marker] && !(c.consent[7] && c.consent[8]);
}

inline bool consent_ineligible(const Candidate& c,const Donor& d) {
    return (d.kdpi>85 && c.high_kdpi_consent==false) || hiv_consent_ineligible(c,d);
}

inline bool screened(const Candidate& c,const Donor& d,std::uint8_t hla,bool minor_at_match,bool en_bloc=false) {
    const bool zero = hla&2, import = c.opo!=d.opo;
    const auto& s = c.screen;
    if (above(d.kdpi, s[2*zero+import]) || (d.kdpi>85 && minor_at_match && !zero && !en_bloc)) return true;
    if (en_bloc && !c.accepts_both_kidneys) return true;
    if (below(d.age_months, s[4+2*import]) || above(d.age_months, s[5+2*import]) ||
        above(d.peak_creat, s[8+import]) || above(d.final_creat, s[10+import]) ||
        above(d.bmi, s[12]) || above(d.warm_time, s[13])) return true;
    if (d.dcd && !c.consent[1+import]) return true;
    for (std::size_t i=0; i<4; ++i) if (d.marks[i] && !c.consent[3+i]) return true;
    return consent_ineligible(c,d) || (d.marks[5] && !c.consent[9]) || (d.marks[6] && !c.consent[10]);
}

inline double rounded_local_points(double distance) {
    const double local = distance<=250 ? 2-2*distance/250.0 : std::max(0.,4-4*(distance-250)/2250.0);
    return std::round(local*100);
}

enum class KidneyScoreAge { adult, age_11_to_17, under_11 };

inline KidneyScoreAge kidney_score_age(double years) {
    return years<11 ? KidneyScoreAge::under_11 : years<18 ? KidneyScoreAge::age_11_to_17 : KidneyScoreAge::adult;
}

inline double waiting_points(const Candidate& c, const Donor& d, Time waited,
                             std::uint8_t hla, double local_points, double distance_weight, KidneyScoreAge age_at_match,
                             std::optional<Time> credited_seconds=std::nullopt, bool en_bloc=false,
                             std::optional<bool> prior_donation=std::nullopt,
                             std::optional<double> documented_cpra_points=std::nullopt) {
    const bool standard_points=d.kdpi<=85 || en_bloc;
    const Time credited_days=std::max<Time>(0,credited_seconds.value_or(waited+c.qual_prior))/day;
    double p = (standard_points ? documented_cpra_points.value_or(c.cpra_score) : 0.) +
               credited_days/365.0;
    if (standard_points) {
        if (prior_donation.value_or(c.prior)) p+=4;
        if (hla&6) p+=2;  // Zero ABDR mismatches also implies zero DR mismatches.
        else if (hla&8) p+=1;
        if ((hla&2) && age_at_match!=KidneyScoreAge::adult)
            p += age_at_match==KidneyScoreAge::under_11 ? 4 : 3;
        if (age_at_match==KidneyScoreAge::under_11 && d.kdpi<35) ++p;
    }
    return std::round((p + distance_weight*local_points/100)*1e6)/1e6;
}
