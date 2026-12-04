#include "future_market.h"
#include "focal_forecast.h"
#include "clinical_responses.h"
#include "donor_interest.h"
#include "initial_reply_clock.h"
#include "kidney_offer_filters.h"
#include "kidney_rank_typing.h"
#include "program_ranges.h"
#include "live_heart.h"
#include "live_lung.h"
#include "live_liver.h"
#include "kidney_rescue.h"
#include <deque>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

constexpr Time prepared_waiting_credit=std::numeric_limits<Time>::min();
constexpr Time zero_waiting_credit=prepared_waiting_credit+1;

struct ReportedCPRA {
    double value, points;
#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
    std::uint16_t tier_key;
#endif
};
ReportedCPRA reported_score(const Candidate& candidate,double value) {
    ReportedCPRA score{value,cpra_points(value)};
#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
    score.tier_key=KidneyTierLookup::candidate_key(candidate,value);
#endif
    return score;
}

struct Listing {
    int person, profile;
    Time listed;
    int active_override = -1;
    std::optional<Time> activity_since;
    bool ever_active = false;
    std::optional<bool> opening_medical_inactivity;
    bool combined_only = false;
    Time credit_start = prepared_waiting_credit;
    std::optional<std::array<Time,2>> score_birthdays;
    std::optional<bool> prior_living_donor;
    std::optional<ReportedCPRA> reported_cpra;
    std::optional<Time> reported_tiebreak;
    int program_profile = -1;
};
struct WaitingCreditUpdate { std::string scenario; int listing; Time second, credit_start; };
struct RegistrationActivity { std::string scenario; int listing; Time second; int active; };
struct WaitingTimeTransfer {
    std::string scenario;
    int earlier, destination, earlier_profile;
    Time second, earlier_removed, earlier_credited_days;
    bool exchange, include_safety_net;
};
struct CandidateProfileUpdate { std::string scenario; int listing, replacement; Time second; };
struct CandidateCPRAUpdate { std::string scenario; int listing; Time second; double value; };
struct OpeningUrgency { bool certified; Time accrued; };

Time read_credit_start(int qualified,Time since,Time effective) {
    if (qualified<0 || qualified>1 || (!qualified && since!=0) ||
        since>effective || since<-10000LL*366*day)
        throw std::runtime_error("Invalid waiting-time qualification date");
    return qualified ? since : zero_waiting_credit;
}
struct Arrival {
    int profile;
    Time arrival, clamp;
    int sides = 0, companion_recovery = -1, lung_sides = -1;
    std::optional<double> kidney_weight_kg;
    int typing_profile = -1;
    std::optional<Time> information_ready{};
    std::optional<std::array<double,2>> kidney_difficulty{};
    std::optional<Location> kidney_transport_origin{};
    std::optional<Time> commitment_ready{};
};
constexpr Time hepatitis_reply_window=3600;
struct HepatitisReply { Time delay; bool accept; };
struct PositiveDonorResult {
    int donor;
    Time second;
    unsigned mask;
    std::array<std::optional<HepatitisReply>,4> replies{};
};
enum class DocumentedReleaseCause { hla, biopsy, organ_specific_test };
struct DocumentedKidneyRelease {
    int donor, listing, sides;
    Time second;
    bool released_match;
    int typing_profile;
    DocumentedReleaseCause cause;
};
struct PairedBiopsyReport {
    int donor;
    Time second;
    double left_difficulty_probability;
    std::optional<double> scar_difference;
};
struct KidneyReturn {
    int listing, active;
    Time relist_after, qualify_after, reinstate_after;
    int reinstated_epts;
    std::optional<int> sampled_epts;
};
using EPTSPriority = std::unordered_map<int,std::vector<std::pair<Time,bool>>>;
enum class PairSplit { keep_together, retain_left, retain_right, release_both };
struct EarlyOpening {
    double minimum_kdpi;
    Time cold_seconds;
    int programs, candidates;
};
struct RankedBatchPolicy {
    double minimum_kdpi, multiplier;
    int percentile, candidate_cap;
    Time window;
};
struct ColdFinalBatchPolicy {
    double minimum_kdpi;
    Time cold_seconds;
    int local_only, candidate_cap;
    Time window;
};
struct Scenario {
    std::string name;
    int first_centers, later_centers, wave_max, cadence, review, teams, provisional_target;
    int info_lead, max_cold, max_elapsed, primary_review, patient_review, crossmatch;
    double distance_weight, primary_odds, program_range_scale, patient_acceptance, release_scale, hard_odds;
    double withdraw_scale;
    int focal_action;
    int max_concurrent_primary_offers = 1;
    double released_kidney_match_probability = 0.;
    int use_prepared_donor_difficulty = 0;
    PairSplit paired_kidney_split = PairSplit::keep_together;
    KidneyRescuePolicy kidney_rescue = KidneyRescuePolicy::native;
    int unaccepted_kidney_update_seconds = 0;
    double released_kidney_assistance_probability = 0.;
    std::optional<EarlyOpening> early_opening;
    std::optional<RankedBatchPolicy> ranked_batch;
    std::optional<ColdFinalBatchPolicy> cold_final_batch;
};

struct BackupWithdrawals {
    std::vector<std::pair<Time,double>> rates;

    explicit BackupWithdrawals(const Path& file) {
        if (file.empty()) return;
        std::ifstream in(file);
        Time end, previous=0;
        double rate;
        while (!(in>>std::ws).eof()) {
            if (!(in>>end>>rate) || end<=previous || rate<0 || !std::isfinite(rate))
                throw std::runtime_error("Invalid backup withdrawal rate");
            rates.emplace_back(end,rate);
            previous=end;
        }
        if (rates.empty()) throw std::runtime_error("Missing backup withdrawal rates");
    }

    Time delay(double uniform,double multiplier) const {
        if (multiplier==0) return 0;
        double remaining=-std::log1p(-uniform);
        Time start=0;
        for (auto [end, rate] : rates) {
            double per_second=rate*multiplier/hour;
            double mass=per_second*(end-start);
            if (per_second>0 && remaining<=mass)
                return start+std::max<Time>(1,static_cast<Time>(std::ceil(remaining/per_second)));
            remaining-=mass;
            start=end;
        }
        return 0;
    }
};

struct WaitlistRates {
    double reactivation, inactivation, first_activation;
    std::array<double,3> exits;
};
struct MedicalUrgencyRates { double per_active_day, on_reactivation; };
constexpr std::array<Time,4> activity_duration_edges{7*day,30*day,90*day,180*day};
constexpr std::array<Time,3> exit_tenure_edges{90*day,365*day,1095*day};
using ActivityDurationRates = std::array<double,activity_duration_edges.size()+1>;
using ActivityRates = std::array<std::array<ActivityDurationRates,3>,4>;
struct MedicalActivityRates {
    double inactivation_share;
    std::array<ActivityDurationRates,2> reactivation; // other or unspecified, too sick
};
using ActivityExitRates = std::array<std::array<std::array<double,3>,2>,4>;
struct MedicalExitRates {
    std::array<double,3> while_medically_inactive, medical_removal_share;
};
using TenureExitRates = std::array<std::array<std::array<std::array<double,3>,exit_tenure_edges.size()+1>,2>,4>;
enum class ActivityChange { reactivation, inactivation, first_activation };

constexpr Time late_outreach_wave = 6*hour;
constexpr int outreach_phases = 3;
constexpr std::array outreach_age_months{216.,540.,780.};
constexpr int outreach_age_cells = outreach_age_months.size()+2;
constexpr int outreach_quarters = 4;
constexpr int positioned_outreach_min_span = 1001;
constexpr std::array<Time,5> continuation_edges{hour,6*hour,24*hour,48*hour,72*hour};
constexpr Time continuation_window = 96*hour;
constexpr int continuation_groups = continuation_edges.size()+2;
constexpr std::array<Time,6> sequence_time_edges{hour,6*hour,12*hour,24*hour,48*hour,72*hour};
constexpr std::array sequence_count_edges{2,4,9};
constexpr int sequence_time_groups = sequence_time_edges.size()+1;
constexpr int sequence_groups = (sequence_count_edges.size()+1)*sequence_time_groups;

struct OutreachWaves {
    std::array<int,samples> programs;
    std::array<Time,samples> next_gap;
};

struct OutreachRange {
    int programs, candidates, rank_span;
    std::array<int,outreach_quarters> program_positions{}, candidate_positions{};
};
struct OutreachContinuation { double probability; std::array<Time,samples> gaps; };
enum class WaveTiming { planned, priority, restored, clamp_residual };

struct ProgramProxyCell {
    double proceeded{};
    std::optional<double> patient_acceptance;
};

constexpr std::array remaining_kidney_rank_limits{30,100,500,1000,5000};
constexpr std::array remaining_kidney_rank_labels{"2-30","31-100","101-500","501-1000","1001-5000"};
constexpr std::array phase_response_rank_limits{1,5,30,100,500,1000,5000};
constexpr std::array refusal_delay_rank_limits{30,499};
constexpr std::array range_reach_size_limits{3,10};
constexpr std::array targeted_rank_limits{1000,2500,5000,10000};

struct ClampOddsByQuality {
    double maximum_kdpi;
    std::vector<std::pair<Time,double>> bands;
    double upper_multiplier = 1.;
};

struct RankOddsByQuality {
    double maximum_kdpi;
    // Shallow/deep, then before/after the first acceptance on this list.
    std::array<std::array<double,2>,2> multiplier;
};

struct Schedule {
    std::optional<KidneyRankTyping> kidney_rank_typing;
    ForecastStart forecast;
    ClinicalResponses clinical;
    DonorInterest donor_interest, donor_program_proceed;
    ProgramRanges program_ranges;
    std::optional<std::array<std::array<int,samples>,range_reach_size_limits.size()+1>> range_refusal_reach;
    std::vector<RestoredAllocation> active_allocations;
    std::vector<std::pair<int,Time>> occupied_teams;
    std::map<int,double> center_interest_odds;
    std::map<std::string,EarlyOpening> early_opening;
    std::map<std::string,RankedBatchPolicy> ranked_batches;
    std::map<std::string,ColdFinalBatchPolicy> cold_final_batches;
    std::vector<std::array<ProgramProxyCell,16>> program_proxy;
    int program_proxy_groups=1;
    bool program_proxy_by_rank=false;
    bool program_proxy_by_phase=false;
    struct PhaseResponseAge {
        double intercept;
        struct Feature { double coefficient, median, missing; };
        std::array<Feature,12> features;
    };
    std::optional<PhaseResponseAge> phase_response_age;
    bool remaining_phase_rates_as_recorded=false;
    std::optional<std::array<double,4>> deep_first_difficulty_odds, deep_remaining_difficulty_odds;
    std::optional<Time> primary_refusal_cap, first_primary_refusal_cap;
    using RefusalDelaySamples = std::array<std::array<Time,samples>,refusal_delay_rank_limits.size()+1>;
    std::optional<std::array<RefusalDelaySamples,2>> primary_refusal_delays;
    int deep_program_rank = 0;
    std::vector<RankOddsByQuality> program_rank_odds;
    std::optional<std::pair<int,int>> program_rank_transition;
    struct InitialRankOdds { int maximum_rank; double pre_clamp, post_clamp; };
    std::vector<InitialRankOdds> initial_rank_odds;
    std::vector<ClampOddsByQuality> primary_clamp_odds;
    const ClampOddsByQuality& clamp_odds_for(double kdpi) const {
        const auto group=std::ranges::lower_bound(primary_clamp_odds,kdpi,{},&ClampOddsByQuality::maximum_kdpi);
        return group==primary_clamp_odds.end() ? primary_clamp_odds.back() : *group;
    }
    int primary_program_teams = 0;
    bool shared_program_teams = false;
    Time primary_review_start_delay = 0;
    Time remaining_kidney_review_delay = 0;
    Time timed_program_clearance = 0;
    static constexpr std::size_t confirmation_samples = 32;
    std::optional<std::array<std::array<Time,2>,confirmation_samples>> remaining_kidney_confirmation;
    bool group_provisional_refusals=false;
    bool reuse_program_refusal_screen=false;
    bool group_after_mate_placement=false;
    bool group_when_all_sides_difficult=false;
    bool group_initial_reply_clock=false;
    bool group_initial_interest_draw=false;
    bool rank_active_candidates_during_holds=false;
    std::optional<std::array<double,2>> remaining_program_relation_odds;
    std::optional<std::array<std::array<double,8>,remaining_kidney_rank_limits.size()>> remaining_kidney_odds;
    std::optional<std::array<std::array<double,2>,16>> recovery_damage;
    InitialReplyClock initial_reply_clock;
    PostAcceptanceClock post_acceptance_clock;
    std::vector<OutreachWaves> outreach;
    std::vector<std::array<std::array<Time,2>,samples>> outreach_clamp_gaps;
    std::optional<std::array<std::array<Time,samples>,2>> outreach_clamp_residual;
    std::vector<std::array<OutreachRange,samples>> outreach_ranges;
    std::vector<std::vector<OutreachRange>> outreach_empirical;
    std::vector<OutreachContinuation> outreach_continuation;
    struct PriorityNoticeWindow {
        enum class Mode { wave, single, anchored, missing };
        Time start_cold, end_cold, spacing;
        Mode mode;
        int candidate_cap=1;
    };
    std::optional<PriorityNoticeWindow> priority_notice_window;
    bool outreach_sequence = false;
    bool outreach_program_intervals = false;
    bool outreach_all_positions = false;
    struct OutOfSequenceScenario {
        double probability;
        Time after_open;
        int minimum_rank, maximum_rank;
        bool review_when_available = false, primary_without_initial_review = false;
        int maximum_attempts = 1;
        Time retry_after = 0;
        std::optional<std::array<double,8>> donor_mix;
        std::optional<std::array<double,targeted_rank_limits.size()>> rank_weights;
        std::optional<std::array<double,6>> distance_weights;
        std::map<std::pair<int,int>,double> program_weights;
    };
    std::optional<OutOfSequenceScenario> out_of_sequence;
    std::vector<Listing> listings;
    std::map<int,std::set<std::string>> planned_registrations;
    std::vector<WaitingCreditUpdate> waiting_credit_updates;
    std::vector<RegistrationActivity> registration_activity;
    std::vector<WaitingTimeTransfer> waiting_time_transfers;
    std::vector<CandidateProfileUpdate> candidate_profile_updates;
    std::vector<CandidateCPRAUpdate> candidate_cpra_updates;
    std::unordered_map<int,OpeningUrgency> opening_urgency;
    std::map<std::string,std::map<int,std::vector<std::pair<Time,Time>>>> safety_net_windows;
    decltype(safety_net_windows) nonliver_safety_net_windows;
    decltype(safety_net_windows) non_a1_windows;
    std::map<std::string,EPTSPriority> epts_priority;
    std::map<int,Time> generated_dialysis_starts;
    std::map<int,Time> generated_waiting_qualification;
    std::vector<Arrival> arrivals;
    std::vector<Donor> donor_profiles;
    bool recorded_kidney_weights = false;
    std::map<int,std::vector<CombinedOffer>> combined_offers;
    std::vector<HeartRegistration> heart_registrations;
    std::vector<std::pair<int,Time>> heart_entries_after_kidney;
    std::unordered_map<int,int> kidney_entries_after_heart;
    Time heart_program_delay = 0, heart_patient_delay = 0;
    double heart_program_proceed = 0, heart_patient_accept = 0;
    std::optional<std::array<double,2>> heart_kidney_responses;
    std::vector<LungRegistration> lung_registrations;
    std::unordered_map<int,std::pair<int,int>> heart_lung_registrations;
    struct ThoracicLiverRegistration { int heart,lung,liver; };
    std::unordered_map<int,ThoracicLiverRegistration> thoracic_liver_registrations;
    bool discretionary_thoracic_liver = false, prefer_lung_liver = false;
    Time lung_program_delay = 0, lung_patient_delay = 0;
    double lung_program_proceed = 0, lung_patient_accept = 0;
    std::vector<LiverRegistration> liver_registrations;
    struct SplitLiverPlan { int primary_profile; Time procurement_start; };
    std::map<int,SplitLiverPlan> split_liver_plans;
    std::unordered_map<int,bool> liver_remainder_willing; // value denotes medical suitability for hospital placement
    struct LiverFollowupDay {
        Time start, end, new_kidney_listing;
        std::vector<std::pair<Time,Time>> priority;
    };
    struct LiverFollowup {
        Time implant_delay;
        bool conditional_kidney_listing;
        std::vector<LiverFollowupDay> days;
    };
    std::map<int,LiverFollowup> liver_followup;
    std::unordered_set<int> conditional_kidney_listings;
    Time liver_program_delay = 0, liver_patient_delay = 0;
    double liver_program_proceed = 0, liver_patient_accept = 0;
    bool discretionary_liver_kidney = false;
    std::vector<bool> kidney_pancreas_only;
    std::optional<KidneyPancreasSettings> live_kidney_pancreas;
    std::vector<KidneyPancreasRegistration> kidney_pancreas_registrations;
    std::vector<IsolatedPancreasRegistration> isolated_pancreas_registrations;
    std::map<int,Time> zero_mismatch_pancreas_procurement;
    std::array<double,2> first_kidney_left{.5,.5}; // transplant program, host OPO
    std::vector<double> first_kidney_left_by_program;
    std::optional<std::array<std::pair<double,double>,2>> kidney_side_biopsy;
    std::vector<std::array<double,8>> national_minimum_bypass;
    std::vector<std::array<double,32>> offer_filter_rates;
    std::vector<std::optional<std::vector<DocumentedOfferFilter>>> documented_offer_filters;
    std::array<WaitlistRates,4> waitlist_rates;
    std::optional<MedicalUrgencyRates> generated_medical_urgency;
    std::optional<ActivityRates> timed_activity_rates;
    std::optional<ActivityExitRates> activity_exit_rates;
    std::optional<std::array<MedicalExitRates,4>> medical_exit_rates;
    std::optional<ActivityDurationRates> medical_death_duration_factors;
    std::optional<ActivityDurationRates> inactive_death_duration_factors;
    std::optional<std::array<MedicalActivityRates,4>> medical_activity_rates;
    std::optional<TenureExitRates> tenure_exit_rates;
    std::optional<std::array<double,2>> registration_closure_rates;
    Time horizon;
    int focal, people = 0;
    std::uint64_t seed;
    bool trace_focal_arrivals = false;
    std::optional<SaveNonuse> save_nonuse;
    std::optional<RescueCalibration> rescue_calibration;
    std::vector<std::pair<Time,Time>> rescue_credits;
    bool save_cold_ischemia=false;
    std::vector<PositiveDonorResult> positive_donor_results;
    std::vector<DocumentedKidneyRelease> documented_kidney_releases;
    std::vector<PairedBiopsyReport> paired_biopsy_reports;
    std::map<int,KidneyReturn> kidney_returns;
    std::unordered_set<int> return_listings;

    Schedule(const Path& path, const Library& data)
        : forecast(path),clinical(path,data.center_location.size()),donor_interest(path),
          donor_program_proceed(path,"donor_program_proceed.tsv"),program_ranges(path),
          initial_reply_clock(path,data.center_location.size()),post_acceptance_clock(path) {
        if (std::filesystem::exists(path/"early_opening.tsv")) {
            auto input=read(path,"early_opening.tsv");
            std::string name;
            EarlyOpening opening{};
            while ((input>>std::ws) && !input.eof()) {
                if (!(input>>name>>opening.minimum_kdpi>>opening.cold_seconds>>opening.programs>>opening.candidates) ||
                    !std::isfinite(opening.minimum_kdpi) || opening.minimum_kdpi<0 || opening.minimum_kdpi>100 ||
                    opening.cold_seconds<0 || opening.cold_seconds>max_market_days*static_cast<Time>(day) ||
                    opening.programs<1 || opening.candidates<1 ||
                    !early_opening.emplace(name,opening).second)
                    throw std::runtime_error("Invalid early opening schedule");
            }
            if (early_opening.empty()) throw std::runtime_error("Missing early opening settings");
        }
        if (std::filesystem::exists(path/"ranked_batches.tsv")) {
            auto input=read(path,"ranked_batches.tsv");
            std::string name;
            RankedBatchPolicy setting{};
            while (!(input>>std::ws).eof()) {
                if (!(input>>name>>setting.minimum_kdpi>>setting.percentile>>setting.multiplier>>
                      setting.candidate_cap>>setting.window) ||
                    !std::isfinite(setting.minimum_kdpi) || setting.minimum_kdpi<0 || setting.minimum_kdpi>100 ||
                    setting.percentile<1 || setting.percentile>100 || !std::isfinite(setting.multiplier) ||
                    setting.multiplier<=0 || setting.multiplier>100 || setting.candidate_cap<1 ||
                    setting.window<1 || setting.window>hour || !ranked_batches.emplace(name,setting).second)
                    throw std::runtime_error("Invalid ranked batch schedule");
            }
            if (ranked_batches.empty()) throw std::runtime_error("Missing ranked batch settings");
        }
        if (std::filesystem::exists(path/"cold_final_batches.tsv")) {
            auto input=read(path,"cold_final_batches.tsv");
            std::string name;
            ColdFinalBatchPolicy setting{};
            while (!(input>>std::ws).eof()) {
                if (!(input>>name>>setting.minimum_kdpi>>setting.cold_seconds>>setting.local_only>>
                      setting.candidate_cap>>setting.window) ||
                    !std::isfinite(setting.minimum_kdpi) || setting.minimum_kdpi<0 || setting.minimum_kdpi>100 ||
                    setting.cold_seconds<0 || setting.cold_seconds>max_market_days*static_cast<Time>(day) ||
                    setting.local_only<0 || setting.local_only>1 || setting.candidate_cap<0 ||
                    setting.window<1 || setting.window>hour || !cold_final_batches.emplace(name,setting).second)
                    throw std::runtime_error("Invalid cold final batch schedule");
            }
            if (cold_final_batches.empty()) throw std::runtime_error("Missing cold final batch settings");
        }
        if (std::filesystem::exists(path/"generated_medical_urgency.tsv")) {
            auto input=read(path,"generated_medical_urgency.tsv");
            auto& rates=generated_medical_urgency.emplace();
            std::string extra;
            if (!(input>>rates.per_active_day>>rates.on_reactivation) || !std::isfinite(rates.per_active_day) ||
                rates.per_active_day<0 || !std::isfinite(rates.on_reactivation) || rates.on_reactivation<0 ||
                rates.on_reactivation>1 || (input>>extra) || !input.eof())
                throw std::runtime_error("Invalid generated medical urgency rates");
        }
        if (std::filesystem::exists(path/"range_refusal_reach.tsv")) {
            auto input=read(path,"range_refusal_reach.tsv");
            auto& counts=range_refusal_reach.emplace();
            for (std::size_t group=0;group<counts.size();++group) {
                for (int sample=0;sample<samples;++sample) {
                    std::size_t group_id;
                    int sample_id;
                    if (!(input>>group_id>>sample_id>>counts[group][sample]) ||
                        group_id!=group || sample_id!=sample || counts[group][sample]<0)
                        throw std::runtime_error("Invalid range refusal reach table");
                }
            }
            std::string extra;
            if (input>>extra || !input.eof()) throw std::runtime_error("Unexpected range refusal reach data");
        }
        if (std::filesystem::exists(path/"out_of_sequence.tsv")) {
            auto input=read(path,"out_of_sequence.tsv");
            OutOfSequenceScenario scenario{};
            std::string extra;
            if (!(input>>scenario.probability>>scenario.after_open>>scenario.minimum_rank>>scenario.maximum_rank) ||
                !std::isfinite(scenario.probability) || scenario.probability<0 || scenario.probability>1 ||
                scenario.after_open<1 || scenario.minimum_rank<2 || scenario.maximum_rank<scenario.minimum_rank)
                throw std::runtime_error("Invalid out-of-sequence scenario");
            while (input>>extra) {
                if (extra=="review_when_available" && !scenario.review_when_available)
                    scenario.review_when_available=true;
                else if (extra=="primary_without_initial_review" && !scenario.primary_without_initial_review)
                    scenario.primary_without_initial_review=true;
                else if (extra=="retry" && scenario.maximum_attempts==1) {
                    if (!(input>>scenario.maximum_attempts>>scenario.retry_after) ||
                        scenario.maximum_attempts<2 || scenario.retry_after<1)
                        throw std::runtime_error("Invalid out-of-sequence retry limit or delay");
                }
                else if (extra=="donor_mix" && !scenario.donor_mix) {
                    for (double& weight:scenario.donor_mix.emplace()) {
                        if (!(input>>weight) || !std::isfinite(weight) || weight<0 ||
                            scenario.probability*weight>1)
                            throw std::runtime_error("Invalid out-of-sequence donor mix");
                    }
                }
                else if (extra=="rank_mix" && !scenario.rank_weights) {
                    for (double& weight:scenario.rank_weights.emplace())
                        if (!(input>>weight) || !std::isfinite(weight) || weight<=0 || weight>1e6)
                            throw std::runtime_error("Invalid out-of-sequence rank mix");
                }
                else throw std::runtime_error("Invalid out-of-sequence workflow option");
            }
            if (!input.eof()) throw std::runtime_error("Could not read the out-of-sequence scenario");
            out_of_sequence=std::move(scenario);
        }
        if (std::filesystem::exists(path/"out_of_sequence_program_weights.tsv")) {
            if (!out_of_sequence) throw std::runtime_error("Program weights require an out-of-sequence scenario");
            auto input=read(path,"out_of_sequence_program_weights.tsv");
            auto& weights=out_of_sequence->distance_weights.emplace();
            const auto valid=[](double weight){ return std::isfinite(weight) && weight>0 && weight<=1e6; };
            for (double& weight:weights) {
                if (!(input>>weight) || !valid(weight)) throw std::runtime_error("Invalid out-of-sequence distance weight");
            }
            std::set<int> known_organizations;
            for (const auto& donor:data.donors) known_organizations.insert(donor.opo);
            while (!(input>>std::ws).eof()) {
                int opo,center;
                double weight;
                if (!(input>>opo>>center>>weight) || !known_organizations.contains(opo) || center<0 ||
                    static_cast<std::size_t>(center)>=data.center_location.size() || !valid(weight) ||
                    !out_of_sequence->program_weights.emplace(std::pair{opo,center},weight).second)
                    throw std::runtime_error("Invalid out-of-sequence program weight");
            }
        }
        if (std::filesystem::exists(path/"remaining_kidney_odds.tsv")) {
            auto input=read(path,"remaining_kidney_odds.tsv");
            auto& rates=remaining_kidney_odds.emplace();
            for (std::size_t group=0;group<rates.size();++group) {
                for (int cell=0;cell<8;++cell) {
                    std::string rank;
                    int high_kdpi,dcd,national;
                    auto& factor=rates[group][cell];
                    if (!(input>>rank>>high_kdpi>>dcd>>national>>factor) || rank!=remaining_kidney_rank_labels[group] ||
                        high_kdpi!=cell/4 || dcd!=(cell/2)%2 || national!=cell%2 || !std::isfinite(factor) || factor<=0)
                        throw std::runtime_error("Invalid remaining-kidney response odds");
                }
            }
            std::string extra;
            if (input>>extra || !input.eof()) throw std::runtime_error("Unexpected remaining-kidney response odds");
        }
        if (std::filesystem::exists(path/"recovery_damage.tsv")) {
            auto input=read(path,"recovery_damage.tsv");
            auto& rates=recovery_damage.emplace();
            for (int cell=0;cell<static_cast<int>(rates.size());++cell) {
                int quality,dcd,difficult;
                auto& [one,two]=rates[cell];
                if (!(input>>quality>>dcd>>difficult>>one>>two) || quality!=cell/4 ||
                    dcd!=(cell/2)%2 || difficult!=1+cell%2 ||
                    !std::isfinite(one) || !std::isfinite(two) || one<0 || two<0 ||
                    one+two>1 || (difficult==1 && two!=0))
                    throw std::runtime_error("Invalid kidney recovery damage rates");
            }
            std::string extra;
            if (input>>extra || !input.eof()) throw std::runtime_error("Unexpected kidney recovery damage rates");
        }
        if (std::filesystem::exists(path/"first_kidney_side.tsv")) {
            auto choice=read(path,"first_kidney_side.tsv");
            constexpr std::array actors{"program","opo"};
            for (std::size_t i=0;i<actors.size();++i) {
                std::string actor;
                double& p=first_kidney_left[i];
                if (!(choice>>actor>>p) || actor!=actors[i] || !std::isfinite(p) || p<0 || p>1)
                    throw std::runtime_error("Invalid first kidney side probabilities");
            }
            std::string extra;
            if (choice>>extra || !choice.eof()) throw std::runtime_error("Unexpected first kidney side data");
        }
        if (std::filesystem::exists(path/"first_kidney_side_by_program.tsv")) {
            auto rates=read(path,"first_kidney_side_by_program.tsv");
            auto& probabilities=first_kidney_left_by_program;
            probabilities.assign(data.center_location.size(),first_kidney_left[0]);
            int previous=-1, center;
            double p;
            while (!(rates>>std::ws).eof()) {
                if (!(rates>>center>>p) || center<=previous || static_cast<std::size_t>(center)>=probabilities.size() ||
                    !std::isfinite(p) || p<0 || p>1) throw std::runtime_error("Invalid program kidney side probability");
                probabilities[center]=p;
                previous=center;
            }
        }
        if (std::filesystem::exists(path/"first_kidney_side_biopsy.tsv")) {
            auto fit=read(path,"first_kidney_side_biopsy.tsv");
            constexpr std::array actors{"program","opo"};
            auto& coefficients=kidney_side_biopsy.emplace();
            for (std::size_t i=0;i<actors.size();++i) {
                std::string actor;
                auto& [intercept,slope]=coefficients[i];
                if (!(fit>>actor>>intercept>>slope) || actor!=actors[i] || !std::isfinite(intercept) || !std::isfinite(slope))
                    throw std::runtime_error("Invalid kidney side biopsy fit");
            }
            if (!(fit>>std::ws).eof()) throw std::runtime_error("Unexpected kidney side biopsy data");
        }
        const auto read_program_rates=[&](const char* filename,auto& table) {
            if (!std::filesystem::exists(path/filename)) return;
            auto rates=read(path,filename);
            table.resize(data.center_location.size());
            for (std::size_t center=0;center<table.size();++center) {
                std::size_t id;
                if (!(rates>>id) || id!=center) throw std::runtime_error(std::string("Invalid program index in ")+filename);
                for (double& probability:table[center]) {
                    if (!(rates>>probability) || !std::isfinite(probability) || probability<0 || probability>1)
                        throw std::runtime_error(std::string("Invalid probability in ")+filename);
                }
            }
            std::string extra;
            if (rates>>extra || !rates.eof()) throw std::runtime_error(std::string("Unexpected rows in ")+filename);
        };
        read_program_rates("national_minimum_bypass.tsv",national_minimum_bypass);
        read_program_rates("kidney_offer_filter_rates.tsv",offer_filter_rates);
        documented_offer_filters=read_documented_offer_filters(path,data.center_location.size());
        trace_focal_arrivals = forecast.active() && std::filesystem::exists(path/"trace_focal_arrivals");
        for (const auto& [name,rule]:forecast.rules) {
            if (rule.later_choice==static_cast<int>(LaterChoice::modeled) && !clinical.active())
                throw std::runtime_error("Modeled focal choices require linked clinical responses: "+name);
        }
        if (std::filesystem::exists(path/"outreach_waves.tsv")) {
            auto input=read(path,"outreach_waves.tsv");
            outreach.resize(2*outreach_phases);
            for (int dcd=0;dcd<2;++dcd) {
                for (int phase=0;phase<outreach_phases;++phase) {
                    auto& wave=outreach[dcd*outreach_phases+phase];
                    for (int sample=0;sample<samples;++sample) {
                        int donor_type,stage,position;
                        auto& programs=wave.programs[sample];
                        auto& gap=wave.next_gap[sample];
                        if (!(input>>donor_type>>stage>>position>>programs>>gap) || donor_type!=dcd ||
                            stage!=phase || position!=sample || programs<1 || gap<1 || gap>48*hour)
                            throw std::runtime_error("Malformed outreach wave model");
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra outreach wave samples");
        }
        if (std::filesystem::exists(path/"outreach_ranges.tsv")) {
            if (outreach.empty()) throw std::runtime_error("Grouped outreach requires a fitted wave clock");
            auto input=read(path,"outreach_ranges.tsv");
            outreach_ranges.resize(2*outreach_phases);
            for (int dcd=0;dcd<2;++dcd) {
                for (int phase=0;phase<outreach_phases;++phase) {
                    auto& group=outreach_ranges[dcd*outreach_phases+phase];
                    for (int sample=0;sample<samples;++sample) {
                        int donor_type,stage,position;
                        auto& range=group[sample];
                        if (!(input>>donor_type>>stage>>position>>range.programs>>range.candidates>>range.rank_span) ||
                            donor_type!=dcd || stage!=phase || position!=sample ||
                            range.programs<1 || range.candidates<range.programs || range.rank_span<1)
                            throw std::runtime_error("Malformed grouped outreach model");
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra grouped outreach samples");
        }
        using NoticeMode=PriorityNoticeWindow::Mode;
        for (const auto& [file,mode]: {
            std::pair{"priority_notice_window.tsv",NoticeMode::wave},
            std::pair{"priority_single_notice.tsv",NoticeMode::single},
            std::pair{"priority_anchored_notice.tsv",NoticeMode::anchored},
            std::pair{"priority_missing_notice.tsv",NoticeMode::missing}}) {
            if (!std::filesystem::exists(path/file)) continue;
            if (priority_notice_window) throw std::runtime_error("Choose one priority notice mode");
            auto input=read(path,file);
            PriorityNoticeWindow window{0,0,0,mode};
            const Time minimum_start=mode==NoticeMode::anchored ? -continuation_window : 0;
            if (!(input>>window.start_cold>>window.end_cold>>window.spacing) ||
                window.start_cold<minimum_start || window.start_cold>=window.end_cold || window.end_cold>continuation_window ||
                window.spacing<0 || window.spacing>continuation_window)
                throw std::runtime_error("Invalid priority notice window");
            if (mode==NoticeMode::missing && !(input>>std::ws).eof() &&
                (!(input>>window.candidate_cap) || window.candidate_cap<1))
                throw std::runtime_error("Invalid missing notice candidate cap");
            if (!(input>>std::ws).eof()) throw std::runtime_error("Invalid priority notice window");
            priority_notice_window=window;
        }
        outreach_sequence=std::filesystem::exists(path/"outreach_sequence.tsv");
        outreach_program_intervals=std::filesystem::exists(path/"outreach_program_intervals");
        outreach_all_positions=std::filesystem::exists(path/"outreach_all_positions");
        if ((outreach_program_intervals || outreach_all_positions) && !std::filesystem::exists(path/"outreach_positioned.tsv"))
            throw std::runtime_error("Program notice ranges need the positioned outreach model");
        const bool continuation_clock=std::filesystem::exists(path/"outreach_continuation.tsv");
        if (outreach_sequence && continuation_clock)
            throw std::runtime_error("Choose one follow-up outreach clock");
        if (outreach_sequence || continuation_clock) {
            if (outreach_ranges.empty()) throw std::runtime_error("Outreach continuation requires grouped outreach");
            auto input=read(path,outreach_sequence ? "outreach_sequence.tsv" : "outreach_continuation.tsv");
            int stages=outreach_sequence ? sequence_groups : continuation_groups;
            outreach_continuation.resize(4*stages);
            for (int dcd=0;dcd<2;++dcd) {
                for (int recovered=1;recovered<=2;++recovered) {
                for (int phase=0;phase<stages;++phase) {
                    auto& group=outreach_continuation[(2*dcd+recovered-1)*stages+phase];
                        for (int sample=0;sample<samples;++sample) {
                            int donor_type,kidneys,stage,position;
                            double probability;
                            auto& gap=group.gaps[sample];
                            if (!(input>>donor_type>>kidneys>>stage>>position>>probability>>gap) || donor_type!=dcd ||
                                kidneys!=recovered || stage!=phase || position!=sample || !std::isfinite(probability) ||
                                probability<0 || probability>1 || gap<1 || gap>continuation_window ||
                                (sample>0 && probability!=group.probability))
                                throw std::runtime_error("Malformed outreach continuation model");
                            group.probability=probability;
                        }
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra outreach continuation samples");
        }
        if (std::filesystem::exists(path/"outreach_clamp_gaps.tsv")) {
            if (outreach.empty() || !outreach_continuation.empty())
                throw std::runtime_error("Clamp-aware gaps require a fitted wave clock without continuation");
            auto input=read(path,"outreach_clamp_gaps.tsv");
            outreach_clamp_gaps.resize(outreach.size());
            for (int dcd=0;dcd<2;++dcd) {
                for (int phase=0;phase<outreach_phases;++phase) {
                    auto& gaps=outreach_clamp_gaps[dcd*outreach_phases+phase];
                    for (int sample=0;sample<samples;++sample) {
                        int type,stage,position;
                        auto& [before,after]=gaps[sample];
                        if (!(input>>type>>stage>>position>>before>>after) || type!=dcd || stage!=phase ||
                            position!=sample || before<1 || after<1 || before>48*hour || after>48*hour)
                            throw std::runtime_error("Malformed clamp-aware outreach gaps");
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra clamp-aware outreach gaps");
        }
        if (std::filesystem::exists(path/"outreach_clamp_residual.tsv")) {
            if (outreach.empty() || !outreach_continuation.empty())
                throw std::runtime_error("Clamp-time outreach updates require a fitted wave clock without continuation");
            auto input=read(path,"outreach_clamp_residual.tsv");
            auto& groups=outreach_clamp_residual.emplace();
            for (int dcd=0;dcd<2;++dcd) {
                for (int sample=0;sample<samples;++sample) {
                    int type,position;
                    auto& delay=groups[dcd][sample];
                    if (!(input>>type>>position>>delay) || type!=dcd || position!=sample ||
                        delay<0 || delay>48*hour)
                        throw std::runtime_error("Malformed clamp-time outreach delay");
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra clamp-time outreach delays");
        }
        const bool positioned_outreach=std::filesystem::exists(path/"outreach_positioned.tsv");
        const bool empirical_outreach=std::filesystem::exists(path/"outreach_empirical.tsv");
        if (positioned_outreach && empirical_outreach)
            throw std::runtime_error("Choose one empirical outreach model");
        if (positioned_outreach || empirical_outreach) {
            if (outreach_ranges.empty()) throw std::runtime_error("Empirical outreach needs the grouped wave model");
            auto input=read(path,positioned_outreach ? "outreach_positioned.tsv" : "outreach_empirical.tsv");
            outreach_empirical.resize(2*outreach_phases*outreach_age_cells);
            int dcd,phase,age;
            OutreachRange range{};
            while (input>>dcd) {
                if (!(input>>phase>>age>>range.programs>>range.candidates>>range.rank_span) ||
                    dcd<0 || dcd>1 || phase<0 || phase>=outreach_phases || age< -1 || age>=outreach_age_cells-1 ||
                    range.programs<1 || range.candidates<range.programs || range.rank_span<1)
                    throw std::runtime_error("Malformed empirical outreach wave");
                if (positioned_outreach) {
                    for (int& count:range.program_positions)
                        if (!(input>>count) || count<0)
                            throw std::runtime_error("Malformed positioned outreach programs");
                    for (int q=0;q<outreach_quarters;++q)
                        if (!(input>>range.candidate_positions[q]) ||
                            range.candidate_positions[q]<range.program_positions[q])
                            throw std::runtime_error("Malformed positioned outreach candidates");
                    if (!range.program_positions[0] ||
                        std::accumulate(range.program_positions.begin(),range.program_positions.end(),0LL)!=range.programs ||
                        std::accumulate(range.candidate_positions.begin(),range.candidate_positions.end(),0LL)!=range.candidates)
                        throw std::runtime_error("Positioned outreach counts disagree with wave totals");
                }
                outreach_empirical[(dcd*outreach_phases+phase)*outreach_age_cells+age+1].push_back(range);
            }
            if (!input.eof()) throw std::runtime_error("Malformed empirical outreach wave file");
            for (int group=0;group<2*outreach_phases;++group)
                if (outreach_empirical[group*outreach_age_cells].empty())
                    throw std::runtime_error("Missing pooled empirical outreach wave group");
        }
        bool legacy_proxy=std::filesystem::exists(path/"program_proxy.tsv");
        bool decision_proxy=std::filesystem::exists(path/"recorded_decisions_proxy.tsv");
        bool age_proxy=std::filesystem::exists(path/"recorded_decisions_age_proxy.tsv");
        bool rank_proxy=std::filesystem::exists(path/"recorded_decisions_rank_proxy.tsv");
        bool phase_proxy=std::filesystem::exists(path/"recorded_decisions_phase_proxy.tsv");
        remaining_phase_rates_as_recorded=std::filesystem::exists(path/"remaining_phase_rates_as_recorded");
        for (const auto& [file, odds]:{
                std::pair{"deep_first_difficulty_odds.tsv",&deep_first_difficulty_odds},
                std::pair{"deep_remaining_difficulty_odds.tsv",&deep_remaining_difficulty_odds}}) {
            if (!std::filesystem::exists(path/file)) continue;
            auto input=read(path,file);
            std::array<double,4> values{};
            if (!(input>>values[0]))
                throw std::runtime_error(std::string("Invalid difficulty multiplier in ")+file);
            if ((input>>std::ws).eof()) values.fill(values[0]);
            else {
                for (std::size_t group=1;group<values.size();++group)
                    if (!(input>>values[group]))
                        throw std::runtime_error(std::string("Expected one or four difficulty multipliers in ")+file);
            }
            if (!(input>>std::ws).eof() || std::ranges::any_of(values,
                    [](double value){ return !std::isfinite(value) || value<=0 || value>1; }))
                throw std::runtime_error(std::string("Invalid difficulty multipliers in ")+file);
            *odds=values;
        }
        for (const auto& [file,cap]:{std::pair{"primary_refusal_cap.tsv",&primary_refusal_cap},
                                     std::pair{"first_primary_refusal_cap.tsv",&first_primary_refusal_cap}}) {
            if (!std::filesystem::exists(path/file)) continue;
            auto input=read(path,file);
            Time value;
            if (!(input>>value) || value<=0 || value>hour || !(input>>std::ws).eof())
                throw std::runtime_error(std::string("Invalid review delay in ")+file);
            *cap=value;
        }
        if (std::filesystem::exists(path/"primary_refusal_delays.tsv")) {
            if (primary_refusal_cap || first_primary_refusal_cap)
                throw std::runtime_error("Choose refusal delay samples or fixed refusal caps");
            auto input=read(path,"primary_refusal_delays.tsv");
            auto& delays=primary_refusal_delays.emplace();
            for (std::size_t phase=0;phase<delays.size();++phase) {
                for (std::size_t band=0;band<delays[phase].size();++band) {
                    int file_phase,file_band;
                    if (!(input>>file_phase>>file_band) || file_phase!=static_cast<int>(phase) || file_band!=static_cast<int>(band))
                        throw std::runtime_error("Invalid primary refusal delay group");
                    for (auto& delay:delays[phase][band])
                        if (!(input>>delay) || delay<=0 || delay>hour)
                            throw std::runtime_error("Invalid primary refusal delay sample");
                }
            }
            if (!(input>>std::ws).eof()) throw std::runtime_error("Unexpected primary refusal delay samples");
        }
        if (std::filesystem::exists(path/"initial_interest_odds_by_rank.tsv")) {
            auto input=read(path,"initial_interest_odds_by_rank.tsv");
            int previous_rank=0;
            while (!(input>>std::ws).eof()) {
                InitialRankOdds factor{};
                if (!(input>>factor.maximum_rank>>factor.pre_clamp>>factor.post_clamp) ||
                    factor.maximum_rank<=previous_rank || !std::isfinite(factor.pre_clamp) ||
                    !std::isfinite(factor.post_clamp) || factor.pre_clamp<=0 || factor.post_clamp<=0)
                    throw std::runtime_error("Invalid initial interest odds by rank");
                initial_rank_odds.push_back(factor);
                previous_rank=factor.maximum_rank;
            }
            if (previous_rank!=std::numeric_limits<int>::max())
                throw std::runtime_error("Initial interest odds must cover every rank");
        }
        if (std::filesystem::exists(path/"program_proceed_odds_by_rank.tsv")) {
            auto input=read(path,"program_proceed_odds_by_rank.tsv");
            if (!(input>>deep_program_rank) || deep_program_rank<2)
                throw std::runtime_error("Program rank odds require a deep rank of at least two");
            while ((input>>std::ws) && !input.eof()) {
                RankOddsByQuality entry{};
                if (!(input>>entry.maximum_kdpi) || !std::isfinite(entry.maximum_kdpi) ||
                    entry.maximum_kdpi<0 || entry.maximum_kdpi>100 ||
                    (!program_rank_odds.empty() && entry.maximum_kdpi<=program_rank_odds.back().maximum_kdpi))
                    throw std::runtime_error("Program rank odds require increasing KDPI limits");
                for (auto& depth:entry.multiplier)
                    for (double& value:depth)
                        if (!(input>>value) || !std::isfinite(value) || value<=0)
                            throw std::runtime_error("Program rank odds require four positive multipliers per KDPI limit");
                program_rank_odds.push_back(entry);
            }
            if (program_rank_odds.empty() || program_rank_odds.back().maximum_kdpi!=100.)
                throw std::runtime_error("Program rank odds must cover KDPI through 100");
        }
        if (std::filesystem::exists(path/"program_proceed_rank_transition.tsv")) {
            auto input=read(path,"program_proceed_rank_transition.tsv");
            int first,last;
            if (program_rank_odds.empty() || !(input>>first>>last) || first<1 ||
                first>=deep_program_rank || last<=deep_program_rank || !(input>>std::ws).eof())
                throw std::runtime_error("Program rank transition must straddle the configured deep rank");
            program_rank_transition=std::pair{first,last};
        }
        const bool use_clamp_odds=std::filesystem::exists(path/"primary_clamp_odds.tsv");
        const bool use_clamp_odds_by_kdpi=std::filesystem::exists(path/"primary_clamp_odds_by_kdpi.tsv");
        if (use_clamp_odds && use_clamp_odds_by_kdpi)
            throw std::runtime_error("Supply one primary clamp odds table");
        if (use_clamp_odds || use_clamp_odds_by_kdpi) {
            auto input=read(path,use_clamp_odds_by_kdpi ? "primary_clamp_odds_by_kdpi.tsv" : "primary_clamp_odds.tsv");
            while ((input>>std::ws) && !input.eof()) {
                double maximum_kdpi=100.;
                Time start;
                double multiplier;
                if ((use_clamp_odds_by_kdpi && !(input>>maximum_kdpi)) ||
                    !(input>>start>>multiplier) || !std::isfinite(multiplier) || multiplier<=0 ||
                    !std::isfinite(maximum_kdpi) || maximum_kdpi<0 || maximum_kdpi>100)
                    throw std::runtime_error("Invalid primary clamp odds");
                if (primary_clamp_odds.empty() || maximum_kdpi!=primary_clamp_odds.back().maximum_kdpi) {
                    if (!primary_clamp_odds.empty() && maximum_kdpi<=primary_clamp_odds.back().maximum_kdpi)
                        throw std::runtime_error("Primary clamp odds require increasing KDPI limits");
                    primary_clamp_odds.push_back({maximum_kdpi,{}});
                }
                auto& group=primary_clamp_odds.back();
                if (group.bands.empty() ? start!=-1 : start<=group.bands.back().first)
                    throw std::runtime_error("Invalid primary clamp odds");
                group.bands.emplace_back(start,multiplier);
                group.upper_multiplier=std::max(group.upper_multiplier,multiplier);
            }
            if (primary_clamp_odds.empty() || primary_clamp_odds.back().maximum_kdpi!=100.)
                throw std::runtime_error("Primary clamp odds must cover KDPI through 100");
            for (const auto& group:primary_clamp_odds)
                if (group.bands.size()<2 || group.bands[1].first!=0)
                    throw std::runtime_error("Primary clamp odds require before-clamp and zero-second entries");
        }
        if (std::filesystem::exists(path/"primary_program_teams.tsv")) {
            auto input=read(path,"primary_program_teams.tsv");
            if (!(input>>primary_program_teams) || primary_program_teams<1 || !(input>>std::ws).eof())
                throw std::runtime_error("Primary program teams require one positive integer");
        }
        shared_program_teams=std::filesystem::exists(path/"shared_program_teams");
        if (shared_program_teams && !primary_program_teams)
            throw std::runtime_error("Shared program teams require primary program teams");
        if (std::filesystem::exists(path/"primary_review_start_delay.tsv")) {
            auto input=read(path,"primary_review_start_delay.tsv");
            if (!(input>>primary_review_start_delay) || primary_review_start_delay<0 || !(input>>std::ws).eof())
                throw std::runtime_error("Primary review start delay requires one nonnegative integer");
        }
        if (std::filesystem::exists(path/"remaining_kidney_review_delay.tsv")) {
            auto input=read(path,"remaining_kidney_review_delay.tsv");
            if (!(input>>remaining_kidney_review_delay) || remaining_kidney_review_delay<0 ||
                remaining_kidney_review_delay>day || !(input>>std::ws).eof())
                throw std::runtime_error("Remaining kidney review delay requires seconds between zero and one day");
        }
        if (std::filesystem::exists(path/"remaining_kidney_confirmation.tsv")) {
            if (std::filesystem::exists(path/"remaining_kidney_review_delay.tsv"))
                throw std::runtime_error("Supply a fixed delay or remaining kidney confirmation samples");
            auto input=read(path,"remaining_kidney_confirmation.tsv");
            for (auto& row:remaining_kidney_confirmation.emplace())
                for (auto& seconds:row)
                    if (!(input>>seconds) || seconds<0 || seconds>day)
                        throw std::runtime_error("Remaining kidney confirmation requires 32 pairs of seconds from zero to one day");
            if (!(input>>std::ws).eof())
                throw std::runtime_error("Unexpected remaining kidney confirmation data");
        }
        if (std::filesystem::exists(path/"timed_program_clearance.tsv")) {
            auto input=read(path,"timed_program_clearance.tsv");
            if (!(input>>timed_program_clearance) || timed_program_clearance<0 ||
                timed_program_clearance>day || !(input>>std::ws).eof())
                throw std::runtime_error("Timed program clearance requires seconds between zero and one day");
        }
        reuse_program_refusal_screen=std::filesystem::exists(path/"reuse_program_refusal_screen");
        group_after_mate_placement=std::filesystem::exists(path/"group_after_mate_placement");
        group_when_all_sides_difficult=std::filesystem::exists(path/"group_when_all_sides_difficult");
        group_initial_reply_clock=std::filesystem::exists(path/"group_initial_reply_clock");
        group_initial_interest_draw=std::filesystem::exists(path/"group_initial_interest_draw");
        group_provisional_refusals=reuse_program_refusal_screen || group_after_mate_placement || group_when_all_sides_difficult ||
            std::filesystem::exists(path/"group_provisional_refusals");
        rank_active_candidates_during_holds=std::filesystem::exists(path/"rank_active_candidates_during_holds");
        if (remaining_phase_rates_as_recorded && !phase_proxy)
            throw std::runtime_error("Recorded remaining-kidney rates require the phase response fit");
        if (std::filesystem::exists(path/"phase_response_age.tsv")) {
            if (!phase_proxy) throw std::runtime_error("Phase response covariates require the phase response fit");
            auto input=read(path,"phase_response_age.tsv");
            auto& fit=phase_response_age.emplace();
            if (!(input>>fit.intercept) || !std::isfinite(fit.intercept))
                throw std::runtime_error("Invalid phase response intercept");
            for (auto& [coefficient,median,missing]:fit.features)
                if (!(input>>coefficient>>median>>missing) ||
                    !std::isfinite(coefficient) || !std::isfinite(median) || !std::isfinite(missing))
                    throw std::runtime_error("Invalid phase response feature");
            if (!(input>>std::ws).eof()) throw std::runtime_error("Unexpected extra phase response coefficients");
        }
        if (std::filesystem::exists(path/"remaining_program_relation.tsv")) {
            if (!phase_proxy) throw std::runtime_error("Remaining-kidney program context requires the phase response fit");
            auto input=read(path,"remaining_program_relation.tsv");
            auto& rates=remaining_program_relation_odds.emplace();
            std::string extra;
            if (!(input>>rates[0]>>rates[1]) || !std::isfinite(rates[0]) || !std::isfinite(rates[1]) ||
                rates[0]<0 || rates[1]<0 || input>>extra || !input.eof())
                throw std::runtime_error("Invalid remaining-kidney program context odds");
        }
        if (legacy_proxy+decision_proxy+age_proxy+rank_proxy+phase_proxy>1)
            throw std::runtime_error("Select one recorded final-response model");
        if (phase_proxy && remaining_kidney_odds)
            throw std::runtime_error("Choose the phase response fit or the remaining-kidney odds adjustment");
        if (legacy_proxy || decision_proxy || age_proxy || rank_proxy || phase_proxy) {
            if (clinical.active() && !clinical.scoped())
                throw std::runtime_error("Market-wide clinical responses replace the recorded final-response proxy");
            auto input=read(path,phase_proxy ? "recorded_decisions_phase_proxy.tsv" :
                            rank_proxy ? "recorded_decisions_rank_proxy.tsv" : age_proxy ? "recorded_decisions_age_proxy.tsv" :
                            decision_proxy ? "recorded_decisions_proxy.tsv" : "program_proxy.tsv");
            int centers=static_cast<int>(data.center_location.size());
            int fitted=centers;
            if (std::filesystem::exists(path/"program_proxy_centers.tsv")) {
                auto count=read(path,"program_proxy_centers.tsv");
                std::string extra;
                if (!(count>>fitted) || fitted<1 || fitted>centers || (count>>extra))
                    throw std::runtime_error("Invalid fitted program count");
            }
            program_proxy_by_rank=rank_proxy || phase_proxy;
            program_proxy_by_phase=phase_proxy;
            program_proxy_groups=phase_proxy ? 1+2*static_cast<int>(phase_response_rank_limits.size()) :
                rank_proxy ? 6 : age_proxy ? 4 : 1;
            const int modeled_rows=(fitted+1)*program_proxy_groups;
            program_proxy.resize((centers+1)*program_proxy_groups);
            for (int row=0;row<modeled_rows;++row) {
                for (int cell=0;cell<16;++cell) {
                    int center_id,group=0,kdpi,dcd,far;
                    auto& rate=program_proxy[row][cell];
                    double accepted, refused=0;
                    if (!(input>>center_id) || (program_proxy_groups>1 && !(input>>group)) ||
                        !(input>>kdpi>>dcd>>far>>accepted) || (!legacy_proxy && !(input>>refused)) ||
                        center_id!=row/program_proxy_groups-1 || group!=row%program_proxy_groups ||
                        kdpi!=cell/4 || dcd!=(cell/2)%2 || far!=cell%2 ||
                        !std::isfinite(accepted) || !std::isfinite(refused) || accepted<=0 ||
                        refused<0 || accepted+refused>=1)
                        throw std::runtime_error("Malformed recorded final-response proxy");
                    rate.proceeded=accepted+refused;
                    if (!legacy_proxy) rate.patient_acceptance=accepted/rate.proceeded;
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra recorded final-response rates");
            for (int row=modeled_rows;row<static_cast<int>(program_proxy.size());++row)
                program_proxy[row]=program_proxy[row%program_proxy_groups];
        }
        for (std::size_t age=0;age<waitlist_rates.size();++age) {
            waitlist_rates[age]={data.switch_rates[0],data.switch_rates[1],data.first_activation_rates[age],data.exit_rates[age]};
        }
        if (std::filesystem::exists(path/"waitlist_rates.tsv")) {
            auto input=read(path,"waitlist_rates.tsv");
            for (int age=0;age<static_cast<int>(waitlist_rates.size());++age) {
                auto& rates=waitlist_rates[age];
                int group;
                if (!(input>>group>>rates.reactivation>>rates.inactivation>>rates.first_activation
                           >>rates.exits[0]>>rates.exits[1]>>rates.exits[2]) || group!=age)
                    throw std::runtime_error("Malformed waitlist model");
                for (double value:{rates.reactivation,rates.inactivation,rates.first_activation,
                                  rates.exits[0],rates.exits[1],rates.exits[2]})
                    if (!std::isfinite(value) || value<0) throw std::runtime_error("Invalid waitlist rate");
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra waitlist rates");
        }
        if (std::filesystem::exists(path/"waitlist_activity_rates.tsv")) {
            auto input=read(path,"waitlist_activity_rates.tsv");
            auto& table=timed_activity_rates.emplace();
            for (int age=0;age<static_cast<int>(table.size());++age) {
                for (int kind=0;kind<static_cast<int>(table[age].size());++kind) {
                    for (int span=0;span<static_cast<int>(table[age][kind].size());++span) {
                        int read_age,read_kind,read_span;
                        auto& rate=table[age][kind][span];
                        if (!(input>>read_age>>read_kind>>read_span>>rate) || read_age!=age || read_kind!=kind ||
                            read_span!=span || !std::isfinite(rate) || rate<0)
                            throw std::runtime_error("Invalid duration-based waitlist activity table");
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra waitlist activity rates");
        }
        if (std::filesystem::exists(path/"waitlist_exit_activity_rates.tsv")) {
            auto input=read(path,"waitlist_exit_activity_rates.tsv");
            auto& table=activity_exit_rates.emplace();
            for (int age=0;age<static_cast<int>(table.size());++age) {
                for (int state=0;state<2;++state) {
                    int read_age,read_state;
                    auto& rates=table[age][state];
                    if (!(input>>read_age>>read_state>>rates[0]>>rates[1]>>rates[2]) ||
                        read_age!=age || read_state!=state || std::any_of(rates.begin(),rates.end(),
                            [](double rate){return !std::isfinite(rate) || rate<0;}))
                        throw std::runtime_error("Invalid waitlist exit rates by activity");
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra waitlist exit rates by activity");
        }
        if (std::filesystem::exists(path/"waitlist_exit_tenure_rates.tsv")) {
            if (!activity_exit_rates) throw std::runtime_error("Waitlist exit rates by tenure require an activity baseline");
            auto input=read(path,"waitlist_exit_tenure_rates.tsv");
            auto& table=tenure_exit_rates.emplace();
            for (int age=0;age<static_cast<int>(table.size());++age) {
                for (int state=0;state<2;++state) {
                    for (int span=0;span<static_cast<int>(table[age][state].size());++span) {
                        int read_age,read_state,read_span;
                        auto& rates=table[age][state][span];
                        if (!(input>>read_age>>read_state>>read_span>>rates[0]>>rates[1]>>rates[2]) ||
                            read_age!=age || read_state!=state || read_span!=span ||
                            std::any_of(rates.begin(),rates.end(),[](double rate){return !std::isfinite(rate) || rate<0;}))
                            throw std::runtime_error("Invalid waitlist exit rates by tenure");
                    }
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra waitlist exit rates by tenure");
        }
        if (std::filesystem::exists(path/"waitlist_medical_exit_rates.tsv")) {
            if (!activity_exit_rates) throw std::runtime_error("Medical exit rates require an activity baseline");
            auto input=read(path,"waitlist_medical_exit_rates.tsv");
            auto& rates=medical_exit_rates.emplace();
            for (int age=0;age<static_cast<int>(rates.size());++age) {
                int row;
                if (!(input>>row) || row!=age) throw std::runtime_error("Invalid medical exit age group");
                for (auto& rate:rates[age].while_medically_inactive) {
                    if (!(input>>rate) || !std::isfinite(rate) || rate<0) throw std::runtime_error("Invalid medical exit rate");
                }
                for (auto& share:rates[age].medical_removal_share) {
                    if (!(input>>share) || !std::isfinite(share) || share<0 || share>1)
                        throw std::runtime_error("Invalid medical removal share");
                }
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra medical exit rates");
        }
        if (std::filesystem::exists(path/"waitlist_medical_death_duration_factors.tsv")) {
            if (!medical_exit_rates) throw std::runtime_error("Medical death duration needs medical exit rates");
            auto input=read(path,"waitlist_medical_death_duration_factors.tsv");
            for (auto& factor:medical_death_duration_factors.emplace()) {
                if (!(input>>factor) || factor<0 || !std::isfinite(factor))
                    throw std::runtime_error("Invalid medical death duration factor");
                for (const auto& rates:*medical_exit_rates)
                    if (!std::isfinite(factor*rates.while_medically_inactive[0]))
                        throw std::runtime_error("Medical death rate exceeds the supported range");
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra medical death duration factors");
        }
        if (std::filesystem::exists(path/"waitlist_inactive_death_duration_factors.tsv")) {
            if (!tenure_exit_rates) throw std::runtime_error("Inactive death duration needs tenure exit rates");
            auto input=read(path,"waitlist_inactive_death_duration_factors.tsv");
            for (auto& factor:inactive_death_duration_factors.emplace()) {
                if (!(input>>factor) || factor<0 || !std::isfinite(factor))
                    throw std::runtime_error("Invalid inactive death duration factor");
                for (const auto& by_age:*tenure_exit_rates)
                    for (const auto& rates:by_age[0])
                        if (!std::isfinite(factor*rates[0]))
                            throw std::runtime_error("Inactive death rate exceeds the supported range");
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra inactive death duration factors");
        }
        if (std::filesystem::exists(path/"waitlist_medical_activity_rates.tsv")) {
            if (!timed_activity_rates || !medical_exit_rates)
                throw std::runtime_error("Medical activity needs duration and medical exit rates");
            auto input=read(path,"waitlist_medical_activity_rates.tsv");
            auto& table=medical_activity_rates.emplace();
            for (int age=0;age<static_cast<int>(table.size());++age) {
                int row;
                auto& rates=table[age];
                if (!(input>>row>>rates.inactivation_share) || row!=age || !std::isfinite(rates.inactivation_share) ||
                    rates.inactivation_share<0 || rates.inactivation_share>1)
                    throw std::runtime_error("Invalid medical inactivation share");
                for (auto& cause:rates.reactivation)
                    for (auto& rate:cause)
                        if (!(input>>rate) || !std::isfinite(rate) || rate<0)
                            throw std::runtime_error("Invalid reactivation rate by reason");
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra medical activity rates");
        }
        for (const auto& [name,rule]:forecast.rules) {
            if (rule.medical_inactivity && !medical_exit_rates)
                throw std::runtime_error("Documented medical inactivity requires its fitted waitlist model: "+name);
        }
        if (std::filesystem::exists(path/"registration_closure_rates.tsv")) {
            auto input=read(path,"registration_closure_rates.tsv");
            auto& rates=registration_closure_rates.emplace();
            for (int state=0;state<2;++state) {
                int expected;
                if (!(input>>expected>>rates[state]) || expected!=state ||
                    !std::isfinite(rates[state]) || rates[state]<0)
                    throw std::runtime_error("Invalid registration closure rates by activity");
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("Unexpected extra registration closure rates");
        }
        if (std::filesystem::exists(path/"save_nonuse.tsv")) save_nonuse.emplace(path);
        save_cold_ischemia=std::filesystem::exists(path/"save_cold_ischemia");
        if (std::filesystem::exists(path/"rescue_acceptance.tsv")) {
            if (save_cold_ischemia) throw std::runtime_error("Choose one rescue final acceptance model");
            rescue_calibration.emplace(path);
        }
        if (std::filesystem::exists(path/"rescue_contact_credits.tsv")) {
            if (!rescue_calibration) throw std::runtime_error("Rescue credits require calibrated rescue");
            auto input=read(path,"rescue_contact_credits.tsv");
            Time at, total;
            while (input>>at>>total) {
                if (at<0 || total<=0 || (!rescue_credits.empty() &&
                    (at<=rescue_credits.back().first || total<=rescue_credits.back().second)))
                    throw std::runtime_error("Invalid rescue contact credit schedule");
                rescue_credits.emplace_back(at,total);
            }
            if (!input.eof() || rescue_credits.empty()) throw std::runtime_error("Missing or malformed rescue credits");
        }
        auto control = read(path, "run.tsv");
        if (!(control >> horizon >> focal >> seed) || horizon<1 || focal< -1)
            throw std::runtime_error("Invalid run controls");
        auto candidates = read(path,"listings.tsv");
        Listing c{};
        while (candidates >> c.person >> c.profile >> c.listed) {
            if (c.person<0 || c.profile<0 || static_cast<std::size_t>(c.profile)>=data.candidates.size() ||
                c.listed>=horizon) throw std::runtime_error("Malformed scheduled listing");
            listings.push_back(c);
            people = std::max(people, c.person+1);
        }
        auto donors = read(path,"arrivals.tsv");
        Arrival d{};
        while (donors >> d.profile >> d.arrival >> d.clamp) {
            if (d.profile<0 || static_cast<std::size_t>(d.profile)>=data.donors.size() ||
                d.arrival>=horizon) throw std::runtime_error("Malformed scheduled donor");
            arrivals.push_back(d);
        }
        if (!candidates.eof() || !donors.eof() || (!forecast.active() && arrivals.empty()) || listings.empty() || focal>=people)
            throw std::runtime_error("Incomplete or invalid market schedule");
        if (std::filesystem::exists(path/"combined_only_kidney.tsv")) {
            auto source=read(path,"combined_only_kidney.tsv");
            for (int row;source>>row;) {
                if (row<0 || static_cast<std::size_t>(row)>=listings.size() || listings[row].combined_only)
                    throw std::runtime_error("Invalid combined-only kidney registration");
                listings[row].combined_only=true;
            }
            if (!source.eof()) throw std::runtime_error("Malformed combined-only kidney registrations");
        }
        if (std::filesystem::exists(path/"center_interest_odds.tsv")) {
            auto center_effects=read(path,"center_interest_odds.tsv");
            int center;
            double multiplier;
            while (center_effects >> center) {
                if (!(center_effects >> multiplier) || center<0 ||
                    static_cast<std::size_t>(center)>=data.center_location.size() ||
                    !std::isfinite(multiplier) || multiplier<=0 || !center_interest_odds.emplace(center,multiplier).second)
                    throw std::runtime_error("Invalid initial response model for a transplant center");
            }
            if (!center_effects.eof() || center_interest_odds.empty())
                throw std::runtime_error("Missing center response effects");
        }
        if (forecast.active() || std::filesystem::exists(path/"snapshot_activity.tsv")) {
            auto activity=read(path,"snapshot_activity.tsv");
            int row, active;
            while (activity >> row) {
                if (!(activity >> active) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                        active<0 || active>1 || listings[row].listed>0 || listings[row].active_override!=-1 ||
                        (active && listings[row].combined_only))
                    throw std::runtime_error("Invalid starting listing activity");
                listings[row].active_override=active;
            }
            if (!activity.eof()) throw std::runtime_error("Malformed starting listing activity");
            if (std::filesystem::exists(path/"opening_medical_urgency.tsv")) {
                auto history=read(path,"opening_medical_urgency.tsv");
                int certified;
                Time accrued;
                while (history>>row) {
                    if (!(history>>certified>>accrued) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                        listings[row].active_override<0 || (certified!=0 && certified!=1) ||
                        accrued<0 || accrued>120LL*366*day || listings[row].listed> -accrued ||
                        !opening_urgency.emplace(row,OpeningUrgency{certified!=0,accrued}).second)
                        throw std::runtime_error("Invalid opening medical urgency history");
                }
                if (!history.eof()) throw std::runtime_error("Malformed opening medical urgency history");
            }
            if (std::filesystem::exists(path/"snapshot_activity_history.tsv")) {
                auto history=read(path,"snapshot_activity_history.tsv");
                Time since;
                int ever;
                while (history>>row) {
                    if (!(history>>since>>ever) || row<0 || static_cast<std::size_t>(row)>=listings.size())
                        throw std::runtime_error("Malformed starting listing activity history");
                    auto& listing=listings[row];
                    if (listing.active_override<0 || listing.activity_since || since<listing.listed || since>0 ||
                        (ever!=0 && ever!=1) || (listing.active_override==1 && !ever))
                        throw std::runtime_error("Invalid starting listing activity history");
                    listing.activity_since=since;
                    listing.ever_active=ever;
                }
                if (!history.eof()) throw std::runtime_error("Malformed starting listing activity history");
            }
            if (std::any_of(listings.begin(), listings.end(), [](const Listing& c) {
                return c.listed<=0 && c.active_override<0;
            })) throw std::runtime_error("Starting listing activity must be provided for each registration");
        }
        if (std::filesystem::exists(path/"opening_inactivity_reason.tsv")) {
            if (!medical_activity_rates)
                throw std::runtime_error("Opening inactivity reasons require fitted medical activity rates");
            auto reasons=read(path,"opening_inactivity_reason.tsv");
            int row, medical;
            while (reasons>>row) {
                if (!(reasons>>medical) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    (medical!=0 && medical!=1))
                    throw std::runtime_error("Invalid opening inactivity reason");
                auto& listing=listings[row];
                if (listing.active_override!=0 || listing.combined_only || !listing.activity_since ||
                    listing.opening_medical_inactivity)
                    throw std::runtime_error("Opening inactivity reason requires one dated inactive kidney registration");
                listing.opening_medical_inactivity=medical!=0;
            }
            if (!reasons.eof()) throw std::runtime_error("Malformed opening inactivity reasons");
        }
        if (std::filesystem::exists(path/"opening_waiting_time_credit.tsv")) {
            auto source=read(path,"opening_waiting_time_credit.tsv");
            int row, qualified;
            Time since;
            while (source>>row) {
                if (!(source>>qualified>>since) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed>0 || listings[row].credit_start!=prepared_waiting_credit)
                    throw std::runtime_error("Invalid opening waiting-time credit");
                listings[row].credit_start=read_credit_start(qualified,since,0);
            }
            if (!source.eof()) throw std::runtime_error("Malformed opening waiting-time credit");
        }
        if (std::filesystem::exists(path/"opening_ranking_tiebreak.tsv")) {
            auto source=read(path,"opening_ranking_tiebreak.tsv");
            int row;
            Time date;
            while (source>>row) {
                if (!(source>>date) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed>0 || listings[row].reported_tiebreak || date>0 || date<-10000LL*366*day)
                    throw std::runtime_error("Invalid opening ranking tiebreak date");
                listings[row].reported_tiebreak=date;
            }
            if (!source.eof()) throw std::runtime_error("Malformed opening ranking tiebreak dates");
        }
        if (std::filesystem::exists(path/"opening_prior_living_donor.tsv")) {
            auto source=read(path,"opening_prior_living_donor.tsv");
            int row, reported;
            while (source>>row) {
                if (!(source>>reported) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed>0 || listings[row].prior_living_donor || (reported!=0 && reported!=1))
                    throw std::runtime_error("Invalid opening prior living donor status");
                listings[row].prior_living_donor=reported!=0;
            }
            if (!source.eof()) throw std::runtime_error("Malformed opening prior living donor status");
        }
        if (std::filesystem::exists(path/"opening_cpra.tsv")) {
            auto source=read(path,"opening_cpra.tsv");
            int row;
            double value;
            while (source>>row) {
                if (!(source>>value) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed>0 || listings[row].reported_cpra || !std::isfinite(value) || value<0 || value>1)
                    throw std::runtime_error("Invalid opening cPRA");
                listings[row].reported_cpra=reported_score(data.candidates[listings[row].profile],value);
            }
            if (!source.eof()) throw std::runtime_error("Malformed opening cPRA");
        }
        if (std::filesystem::exists(path/"score_birthdays.tsv")) {
            auto birthdays=read(path,"score_birthdays.tsv");
            int row;
            Time eleven,eighteen;
            while (birthdays>>row) {
                if (!(birthdays>>eleven>>eighteen) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed>0 || listings[row].score_birthdays ||
                    eleven<-120LL*366*day || eleven>11LL*366*day ||
                    eighteen<-120LL*366*day || eighteen>18LL*366*day ||
                    eighteen-eleven<7LL*365*day || eighteen-eleven>7LL*366*day)
                    throw std::runtime_error("Malformed documented pediatric scoring birthdays");
                listings[row].score_birthdays=std::array{eleven,eighteen};
            }
            if (!birthdays.eof()) throw std::runtime_error("Malformed pediatric scoring birthday table");
        }
        if (forecast.active() && focal<0) throw std::runtime_error("A forecast needs a focal patient");
        if (forecast.active() || std::filesystem::exists(path/"active_allocations.tsv") ||
            std::filesystem::exists(path/"occupied_teams.tsv")) {
            int first_active = forecast.has_offer();
            if (std::filesystem::exists(path/"active_allocations.tsv")) {
                auto file=read(path,"active_allocations.tsv");
                int count;
                std::string extra;
                if (!(file>>count) || count<1 || static_cast<std::size_t>(count)+first_active>arrivals.size() || (file>>extra))
                    throw std::runtime_error("Malformed count of pre-existing donor allocations");
                for (int run=first_active;run<first_active+count;++run)
                    active_allocations.emplace_back(path/("active_"+std::to_string(run)),false);
            }
            if (static_cast<std::size_t>(restored_count())>arrivals.size())
                throw std::runtime_error("A starting allocation is missing its donor");
            if (std::filesystem::exists(path/"occupied_teams.tsv")) {
                auto file=read(path,"occupied_teams.tsv");
                int center;
                Time remaining;
                while (file >> center) {
                    if (!(file>>remaining) || center<0 || static_cast<std::size_t>(center)>=data.center_location.size() || remaining<=0)
                        throw std::runtime_error("Invalid occupied hospital review team");
                    occupied_teams.emplace_back(center,remaining);
                }
                if (!file.eof()) throw std::runtime_error("Malformed occupied hospital review teams");
            }
            std::set<int> holding;
            for (int run=0;run<restored_count();++run) {
                const auto& start=restored(run);
                if (arrivals[run].arrival>0 || data.donors[arrivals[run].profile].sides!=start.recovered_mask())
                    throw std::runtime_error("Starting donor availability does not agree with the allocation state");
                std::set<int> primary_recipients;
                std::vector<int> held_recipients;
                for (const auto* match:std::array<const RestoredAllocation*,2>{&start,start.other_match.get()}) {
                    if (!match) continue;
                    if (match->match_started && *match->match_started<arrivals[run].arrival)
                        throw std::runtime_error("A starting match predates its donor arrival");
                    const int queued=static_cast<int>(PrimaryPhase::queued_program_review);
                    if (match->phase==queued || (match->other_primary && match->other_primary->phase==queued)) {
                        if (!primary_program_teams)
                            throw std::runtime_error("A queued starting primary requires primary program teams");
                        const Time opened=match->match_started.value_or(arrivals[run].arrival);
                        if ((match->phase==queued && opened>-match->primary_elapsed) ||
                            (match->other_primary && match->other_primary->phase==queued && opened>-match->other_primary->elapsed))
                            throw std::runtime_error("A queued starting primary predates its match");
                    }
                    for (const auto& ranked:match->ranks) {
                        if (static_cast<std::size_t>(ranked.listing)>=listings.size() || listings[ranked.listing].listed>0)
                            throw std::runtime_error("A starting allocation references a listing outside the starting snapshot");
                    }
                    std::set<int> offered;
                    for (int pos=0;pos<static_cast<int>(match->ranks.size());++pos) {
                        const auto& ranked=match->ranks[pos];
                        int recipient=listings[ranked.listing].person;
                        if (pos==match->primary_position || pos==match->other_primary_position) {
                            if (!primary_recipients.insert(recipient).second)
                                throw std::runtime_error("Two starting primaries cannot go to the same patient");
                            offered.insert(recipient);
                            if (offered.size()==2) break;
                        } else if (auto status=static_cast<IndexStatus>(ranked.status); match->other_primary &&
                                   status!=IndexStatus::closed && status!=IndexStatus::held &&
                                   !offered.contains(recipient)) {
                            throw std::runtime_error("A higher-ranked patient has no resolved or ongoing primary offer");
                        }
                    }
                    for (const auto& hold:match->holds) {
                        if (hold.listing<0) continue;
                        int holder=listings[hold.listing].person;
                        if ((holder==focal && forecast.has_offer()) || !holding.insert(holder).second || hold.final_check<arrivals[run].clamp)
                            throw std::runtime_error("Invalid or conflicting kidney hold in the starting market");
                        held_recipients.push_back(holder);
                    }
                }
                if (start.other_match && std::any_of(held_recipients.begin(),held_recipients.end(),
                    [&](int holder) { return primary_recipients.contains(holder); }))
                    throw std::runtime_error("A starting primary and hold from the same donor cannot go to one patient");
            }
        }
        if (forecast.active()) {
            if (forecast.has_offer()) {
                const auto& current=listings[forecast.focal_listing];
                if (current.person!=focal || current.active_override!=1)
                    throw std::runtime_error("The index offer must be for an active listing of the focal patient");
            }
            if (std::filesystem::exists(path/"planned_registrations.tsv")) {
                int row, active;
                std::set<int> incumbents;
                for (const auto& listing:listings)
                    if (listing.listed<=0) incumbents.insert(listing.person);
                auto planned = read(path,"planned_registrations.tsv");
                std::string scenario;
                while (planned >> row) {
                    if (!(planned>>scenario>>active) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                        listings[row].listed<=0 || !incumbents.contains(listings[row].person) || active<0 || active>1 ||
                        !forecast.rules.contains(scenario) || !planned_registrations[row].insert(scenario).second ||
                        (listings[row].active_override!=-1 && listings[row].active_override!=active))
                        throw std::runtime_error("Invalid planned registration");
                    listings[row].active_override=active;
                }
                if (!planned.eof()) throw std::runtime_error("Malformed planned registrations");
            }
            if (std::filesystem::exists(path/"waiting_time_credit_updates.tsv")) {
                auto source=read(path,"waiting_time_credit_updates.tsv");
                std::set<std::tuple<std::string,int,Time>> seen;
                WaitingCreditUpdate update{};
                int qualified;
                Time since;
                while (source>>update.scenario) {
                    if (!(source>>update.listing>>update.second>>qualified>>since) ||
                        !forecast.rules.contains(update.scenario) || update.listing<0 ||
                        static_cast<std::size_t>(update.listing)>=listings.size() || update.second<=0 ||
                        update.second>=horizon || update.second<listings[update.listing].listed ||
                        !seen.emplace(update.scenario,update.listing,update.second).second)
                        throw std::runtime_error("Invalid scheduled waiting-time credit update");
                    if (listings[update.listing].listed>0) {
                        auto plan=planned_registrations.find(update.listing);
                        if (plan==planned_registrations.end() || !plan->second.contains(update.scenario))
                            throw std::runtime_error("Waiting-time credit update requires a registration in this scenario");
                    }
                    update.credit_start=read_credit_start(qualified,since,update.second);
                    waiting_credit_updates.push_back(update);
                }
                if (!source.eof()) throw std::runtime_error("Malformed waiting-time credit updates");
            }
            if (std::filesystem::exists(path/"waiting_time_transfers.tsv")) {
                auto source=read(path,"waiting_time_transfers.tsv");
                std::set<std::tuple<std::string,Time,int>> touched;
                std::set<std::pair<std::string,int>> moved;
                WaitingTimeTransfer transfer{};
                int exchange, include_safety_net;
                while (source>>transfer.scenario) {
                    if (!(source>>transfer.second>>transfer.earlier>>transfer.destination>>transfer.earlier_profile>>
                          exchange>>transfer.earlier_removed>>transfer.earlier_credited_days>>include_safety_net) ||
                        !forecast.rules.contains(transfer.scenario) || transfer.second<=0 || transfer.second>=horizon ||
                        transfer.earlier< -1 || transfer.earlier_profile<0 ||
                        static_cast<std::size_t>(transfer.earlier_profile)>=data.candidates.size() ||
                        (exchange!=0 && exchange!=1) || (include_safety_net!=0 && include_safety_net!=1))
                        throw std::runtime_error("Invalid waiting-time transfer");
                    const auto check_listing=[&](int row) {
                        if (row<0 || static_cast<std::size_t>(row)>=listings.size() || listings[row].listed>transfer.second ||
                            (listings[row].listed>0 && (!planned_registrations.contains(row) ||
                                                     !planned_registrations.at(row).contains(transfer.scenario))) ||
                            !touched.emplace(transfer.scenario,transfer.second,row).second)
                            throw std::runtime_error("Waiting-time transfer needs distinct registrations in this scenario");
                    };
                    check_listing(transfer.destination);
                    const auto& destination=listings[transfer.destination];
                    const auto& earlier=data.candidates[transfer.earlier_profile];
                    const auto& next=data.candidates[destination.profile];
                    if (earlier.center==next.center)
                        throw std::runtime_error("Waiting-time transfer needs different programs");
                    if (transfer.earlier>=0) {
                        check_listing(transfer.earlier);
                        const auto& listing=listings[transfer.earlier];
                        if (listing.person!=destination.person || listing.profile!=transfer.earlier_profile ||
                            listing.listed>destination.listed || transfer.earlier_removed!=0 || transfer.earlier_credited_days!=-1)
                            throw std::runtime_error("Waiting-time transfer needs an earlier registration for the same person");
                    } else if (exchange || earlier.source_person!=next.source_person || transfer.earlier_removed>0 ||
                               transfer.earlier_removed<-10000LL*366*day || transfer.earlier_credited_days< -1 ||
                               transfer.earlier_credited_days>10000LL*366) {
                        throw std::runtime_error("Invalid previously removed registration in waiting-time transfer");
                    }
                    transfer.exchange=exchange!=0;
                    transfer.include_safety_net=include_safety_net!=0;
                    if (!transfer.exchange && !moved.emplace(transfer.scenario,transfer.earlier_profile).second)
                        throw std::runtime_error("A closing registration can only be transferred once per scenario");
                    waiting_time_transfers.push_back(transfer);
                }
                if (!source.eof()) throw std::runtime_error("Malformed waiting-time transfers");
            }
            if (std::filesystem::exists(path/"candidate_profile_updates.tsv")) {
                auto source=read(path,"candidate_profile_updates.tsv");
                std::set<std::tuple<std::string,int,Time>> seen;
                CandidateProfileUpdate update{};
                while (source>>update.scenario) {
                    if (!(source>>update.listing>>update.replacement>>update.second) ||
                        !forecast.rules.contains(update.scenario) || update.listing<0 ||
                        static_cast<std::size_t>(update.listing)>=listings.size() ||
                        update.replacement<0 || static_cast<std::size_t>(update.replacement)>=data.candidates.size() ||
                        update.second<=0 || update.second>=horizon || update.second<listings[update.listing].listed ||
                        !seen.emplace(update.scenario,update.listing,update.second).second)
                        throw std::runtime_error("Invalid scheduled candidate profile update");
                    auto plan=planned_registrations.find(update.listing);
                    if (listings[update.listing].listed>0 &&
                        (plan==planned_registrations.end() || !plan->second.contains(update.scenario)))
                        throw std::runtime_error("Candidate profile update requires a registration in this scenario");
                    const auto& original=data.candidates[listings[update.listing].profile];
                    const auto& next=data.candidates[update.replacement];
                    if (std::tie(original.source_person,original.center,original.opo,original.abo,original.age,original.age_band,
                                 original.qual_prior,original.tie_prior,original.location.lon,original.location.lat)!=
                        std::tie(next.source_person,next.center,next.opo,next.abo,next.age,next.age_band,
                                 next.qual_prior,next.tie_prior,next.location.lon,next.location.lat))
                        throw std::runtime_error("Candidate profile update changes registration identity or listing history");
                    candidate_profile_updates.push_back(update);
                }
                if (!source.eof()) throw std::runtime_error("Malformed candidate profile updates");
            }
        }
        if (std::filesystem::exists(path/"registration_activity.tsv")) {
            auto source=read(path,"registration_activity.tsv");
            std::map<std::pair<std::string,int>,Time> end;
            std::set<std::tuple<std::string,int,Time,int>> seen;
            RegistrationActivity event{};
            while (source>>event.scenario) {
                if (!(source>>event.listing>>event.second>>event.active) ||
                    (forecast.active() && !forecast.rules.contains(event.scenario)) ||
                    event.listing<0 || static_cast<std::size_t>(event.listing)>=listings.size() ||
                    event.second<=0 || (event.active>=0 && event.second>horizon) || event.second<listings[event.listing].listed ||
                    event.active< -1 || event.active>2 ||
                    !seen.emplace(event.scenario,event.listing,event.second,event.active<0 ? -1 : 0).second)
                    throw std::runtime_error("Invalid documented kidney registration activity");
                if (listings[event.listing].listed>0 && (!planned_registrations.contains(event.listing) ||
                    !planned_registrations.at(event.listing).contains(event.scenario)))
                    throw std::runtime_error("Documented activity needs a registration in this scenario");
                if (event.active<0 && (event.second<=listings[event.listing].listed ||
                    !end.emplace(std::pair{event.scenario,event.listing},event.second).second))
                    throw std::runtime_error("A documented activity interval needs one end after listing");
                registration_activity.push_back(event);
            }
            if (!source.eof()) throw std::runtime_error("Malformed documented registration activity");
            for (const auto& row:registration_activity) {
                const auto until=end.find({row.scenario,row.listing});
                if (until==end.end() || (row.second>=until->second && row.active>=0))
                    throw std::runtime_error("A documented activity change must precede its coverage end");
            }
        }
        if (std::filesystem::exists(path/"candidate_cpra_updates.tsv")) {
            auto source=read(path,"candidate_cpra_updates.tsv");
            std::set<std::tuple<std::string,int,Time>> seen;
            CandidateCPRAUpdate update{};
            while (source>>update.scenario) {
                if (!(source>>update.listing>>update.second>>update.value) ||
                    (forecast.active() && !forecast.rules.contains(update.scenario)) || update.listing<0 ||
                    static_cast<std::size_t>(update.listing)>=listings.size() ||
                    update.second<=0 || update.second>=horizon || update.second<listings[update.listing].listed ||
                    !std::isfinite(update.value) || update.value<0 || update.value>1 ||
                    !seen.emplace(update.scenario,update.listing,update.second).second)
                    throw std::runtime_error("Invalid dated candidate cPRA");
                const auto plan=planned_registrations.find(update.listing);
                if (plan!=planned_registrations.end() && !plan->second.contains(update.scenario))
                    throw std::runtime_error("A dated cPRA needs a registration in this scenario");
                candidate_cpra_updates.push_back(update);
            }
            if (!source.eof()) throw std::runtime_error("Malformed dated candidate cPRA");
        }
        if (std::filesystem::exists(path/"epts_priority.tsv")) {
            auto source=read(path,"epts_priority.tsv");
            std::string scenario;
            Time second;
            int row,top;
            while (source>>scenario) {
                if (!(source>>row>>second>>top) || (scenario!="*" && !forecast.rules.contains(scenario)) || row<0 ||
                    static_cast<std::size_t>(row)>=listings.size() ||
                    second<std::max<Time>(0,listings[row].listed) || second>=horizon || (top!=0 && top!=1))
                    throw std::runtime_error("Invalid scheduled EPTS band");
                auto plan=planned_registrations.find(row);
                if (scenario=="*") {
                    if (plan!=planned_registrations.end())
                        throw std::runtime_error("Shared EPTS bands cannot apply to a scenario-specific registration");
                } else if (listings[row].listed>0) {
                    if (plan==planned_registrations.end() || !plan->second.contains(scenario))
                        throw std::runtime_error("EPTS bands require a registration in this scenario");
                }
                auto& timeline=epts_priority[scenario][row];
                if (!timeline.empty() && timeline.back().first>=second)
                    throw std::runtime_error("EPTS bands must be ordered by effective time");
                timeline.emplace_back(second,top!=0);
            }
            if (!source.eof()) throw std::runtime_error("Malformed EPTS priority table");
        }
        if (std::filesystem::exists(path/"generated_listing_activity.tsv")) {
            auto source=read(path,"generated_listing_activity.tsv");
            std::vector<Time> first_listing(people,horizon);
            for (const auto& c:listings) first_listing[c.person]=std::min(first_listing[c.person],c.listed);
            int row, active;
            while (source>>row) {
                if (!(source>>active) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    active<0 || active>1 || listings[row].listed<=0 || listings[row].active_override!=-1 ||
                    first_listing[listings[row].person]!=listings[row].listed)
                    throw std::runtime_error("Generated starting activity requires an ordinary first registration");
                listings[row].active_override=active;
            }
            if (!source.eof()) throw std::runtime_error("Malformed generated starting activity");
        }
        if (std::filesystem::exists(path/"generated_waiting_credit.tsv")) {
            auto source=read(path,"generated_waiting_credit.tsv");
            int row, qualified;
            Time second;
            while (source>>row) {
                if (!(source>>qualified>>second) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    listings[row].listed<=0 || planned_registrations.contains(row) ||
                    listings[row].credit_start!=prepared_waiting_credit || second>=horizon)
                    throw std::runtime_error("Invalid generated waiting-time credit");
                const auto credit=read_credit_start(qualified,second,horizon);
                auto& listing=listings[row];
                if (credit>listing.listed) generated_waiting_qualification.emplace(row,credit);
                listing.credit_start=credit>listing.listed ? zero_waiting_credit : credit;
            }
            if (!source.eof()) throw std::runtime_error("Malformed generated waiting-time credit");
        }
        if (std::filesystem::exists(path/"generated_dialysis_starts.tsv")) {
            auto source=read(path,"generated_dialysis_starts.tsv");
            std::unordered_map<int,Time> first_listing;
            for (std::size_t i=0;i<listings.size();++i) {
                if (planned_registrations.contains(i)) continue;
                const auto& entry=listings[i];
                auto [found,inserted]=first_listing.emplace(entry.person,entry.listed);
                if (!inserted) found->second=std::min(found->second,entry.listed);
            }
            int person;
            Time second;
            while (source>>person) {
                auto first=first_listing.find(person);
                if (!(source>>second) || first==first_listing.end() || first->second<=0 ||
                    second<=first->second || second>=horizon || !generated_dialysis_starts.emplace(person,second).second)
                    throw std::runtime_error("Invalid generated dialysis start");
            }
            if (!source.eof()) throw std::runtime_error("Malformed generated dialysis start table");
        }
        for (const auto& [file,recorded]: {
            std::pair{"kidney_safety_net.tsv",&safety_net_windows},
            std::pair{"kidney_nonliver_safety_net.tsv",&nonliver_safety_net_windows},
            std::pair{"kidney_non_a1_eligibility.tsv",&non_a1_windows}}) {
            if (!std::filesystem::exists(path/file)) continue;
            auto source=read(path,file);
            std::string scenario;
            int row;
            Time start,end;
            const bool non_a1=recorded==&non_a1_windows;
            while (source>>scenario) {
                if (!(source>>row>>start>>end) || !forecast.rules.contains(scenario) ||
                    row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    start<0 || start>=horizon+non_a1 || end<start || end>horizon+non_a1 ||
                    (end==start && end!=0) || (end>0 && start<listings[row].listed))
                    throw std::runtime_error(std::string("Invalid eligibility window in ")+file);
                if (non_a1 && data.candidates[listings[row].profile].abo!=4)
                    throw std::runtime_error("Non-A1 eligibility requires a blood type B registration");
                if (listings[row].listed>0) {
                    auto plan=planned_registrations.find(row);
                    if (plan==planned_registrations.end() || !plan->second.contains(scenario))
                        throw std::runtime_error(std::string("Eligibility window requires a registration in ")+file);
                }
                auto& windows=(*recorded)[scenario][row];
                if (!windows.empty() && (windows.back().second==0 || windows.back().second>=start))
                    throw std::runtime_error(std::string("Eligibility windows must be ordered and disjoint in ")+file);
                windows.emplace_back(start,end);
            }
            if (!source.eof()) throw std::runtime_error(std::string("Malformed table ")+file);
        }
        for (std::size_t run=restored_count();run<arrivals.size();++run) {
            if (arrivals[run].arrival<0) throw std::runtime_error("An earlier donor requires a starting allocation state");
        }
        for (const auto& [file,ready,error]: {
            std::tuple{"arrival_information_ready.tsv",&Arrival::information_ready,"Invalid donor information-ready time"},
            std::tuple{"arrival_commitment_ready.tsv",&Arrival::commitment_ready,"Invalid donor commitment-ready time"}}) {
            if (!std::filesystem::exists(path/file)) continue;
            auto input=read(path,file);
            int run;
            Time second;
            while (input>>std::ws && !input.eof()) {
                if (!(input>>run>>second) || run<restored_count() || static_cast<std::size_t>(run)>=arrivals.size() ||
                    second<arrivals[run].arrival || arrivals[run].*ready)
                    throw std::runtime_error(error);
                arrivals[run].*ready=second;
            }
        }
        donor_profiles.reserve(arrivals.size());
        for (const auto& arrival:arrivals) donor_profiles.push_back(data.donors[arrival.profile]);
        if (std::filesystem::exists(path/"arrival_donor_demographics.tsv")) {
            auto file=read(path,"arrival_donor_demographics.tsv");
            int run,previous=restored_count()-1;
            double months,bmi;
            while (file>>std::ws && !file.eof()) {
                if (!(file>>run>>months>>bmi) || run<=previous || static_cast<std::size_t>(run)>=arrivals.size() ||
                    !(months==-1 || (months>=0 && months<=120*12)) || !(bmi==-1 || (bmi>0 && bmi<=100)))
                    throw std::runtime_error("Invalid arrival donor age or BMI");
                auto& profile=donor_profiles[run];
                if (months>=0) profile.age_months=months;
                if (bmi>0) profile.bmi=bmi;
                previous=run;
            }
        }
        if (std::filesystem::exists(path/"arrival_supply.tsv")) {
            auto file=read(path,"arrival_supply.tsv");
            int run,sides;
            while (file>>run) {
                if (!(file>>sides) || run<restored_count() || static_cast<std::size_t>(run)>=arrivals.size() ||
                    sides<1 || sides>3 || arrivals[run].sides!=0)
                    throw std::runtime_error("Invalid generated donor kidney supply");
                arrivals[run].sides=sides;
            }
            if (!file.eof()) throw std::runtime_error("Malformed generated donor kidney supply");
        }
        if (std::filesystem::exists(path/"arrival_kidney_difficulty.tsv")) {
            auto file=read(path,"arrival_kidney_difficulty.tsv");
            int run,previous=restored_count()-1;
            double one,two;
            while (file>>std::ws && !file.eof()) {
                if (!(file>>run>>one>>two) || run<=previous || static_cast<std::size_t>(run)>=arrivals.size() ||
                    !std::isfinite(one) || !std::isfinite(two) || one<0 || two<0 || one+two>1.00000001)
                    throw std::runtime_error("Invalid arrival kidney difficulty");
                auto& arrival=arrivals[run];
                const int supply=arrival.sides ? arrival.sides : donor_profiles[run].sides;
                if (supply!=3) throw std::runtime_error("Arrival kidney difficulty requires two recovered kidneys");
                arrival.kidney_difficulty=std::array{one,two};
                previous=run;
            }
        }
        if (std::filesystem::exists(path/"arrival_kdpi.tsv")) {
            auto file=read(path,"arrival_kdpi.tsv");
            int run;
            double score;
            std::set<int> seen;
            while (file>>run) {
                if (!(file>>score) || run<restored_count() || static_cast<std::size_t>(run)>=arrivals.size() ||
                    !std::isfinite(score) || score<0 || score>100 || !seen.insert(run).second)
                    throw std::runtime_error("Invalid generated donor KDPI");
                donor_profiles[run].kdpi=score;
            }
            if (!file.eof()) throw std::runtime_error("Malformed generated donor KDPI");
        }
        if (std::filesystem::exists(path/"arrival_donor_typing.tsv")) {
            auto file=read(path,"arrival_donor_typing.tsv");
            int donor, profile;
            while (file>>std::ws && !file.eof()) {
                if (!(file>>donor>>profile) || donor<restored_count() || static_cast<std::size_t>(donor)>=arrivals.size() ||
                    profile<0 || static_cast<std::size_t>(profile)>=data.donors.size() ||
                    arrivals[donor].typing_profile>=0 || data.donors[profile].abo!=donor_profiles[donor].abo)
                    throw std::runtime_error("Invalid generated donor typing");
                arrivals[donor].typing_profile=profile;
            }
        }
        if (std::filesystem::exists(path/"kidney_rank_typing.tsv")) {
            auto typing=read(path,"kidney_rank_typing.tsv");
            kidney_rank_typing.emplace(typing,arrivals.size(),restored_count(),listings.size());
        }
        recorded_kidney_weights=std::filesystem::exists(path/"arrival_kidney_weights.tsv");
        if (recorded_kidney_weights) {
            auto file=read(path,"arrival_kidney_weights.tsv");
            for (std::size_t i=restored_count();i<arrivals.size();++i) {
                int run;
                double kg;
                if (!(file>>run>>kg) || run!=static_cast<int>(i) || !std::isfinite(kg) || kg<0 || kg>500)
                    throw std::runtime_error("Expected one weight in kilograms for each generated kidney donor");
                arrivals[i].kidney_weight_kg=kg;
            }
            if (!(file>>std::ws).eof())
                throw std::runtime_error("Unexpected generated kidney donor weights");
        }
        if (std::filesystem::exists(path/"arrival_kidney_transport_origins.tsv")) {
            if (!post_acceptance_clock.active())
                throw std::runtime_error("Donor kidney transport origins require staged kidney transport");
            auto file=read(path,"arrival_kidney_transport_origins.tsv");
            int run,previous=restored_count()-1;
            Location origin{};
            while (file>>std::ws && !file.eof()) {
                if (!(file>>run>>origin.lon>>origin.lat) || run<=previous || static_cast<std::size_t>(run)>=arrivals.size() ||
                    !std::isfinite(origin.lon) || !std::isfinite(origin.lat) ||
                    std::abs(origin.lon)>180 || std::abs(origin.lat)>90)
                    throw std::runtime_error("Invalid generated donor kidney transport origin");
                arrivals[run].kidney_transport_origin=origin;
                previous=run;
            }
        }
        if (std::filesystem::exists(path/"arrival_kidney_origins.tsv")) {
            auto file=read(path,"arrival_kidney_origins.tsv");
            int run;
            Location origin{};
            while (file>>run) {
                if (!(file>>origin.lon>>origin.lat) || run<restored_count() || static_cast<std::size_t>(run)>=arrivals.size() ||
                    donor_profiles[run].kidney_match_origin || !std::isfinite(origin.lon) || !std::isfinite(origin.lat) ||
                    std::abs(origin.lon)>180 || std::abs(origin.lat)>90)
                    throw std::runtime_error("Invalid generated donor kidney match origin");
                donor_profiles[run].kidney_match_origin=origin;
            }
            if (!file.eof()) throw std::runtime_error("Malformed generated donor kidney match origins");
        }
        if (std::filesystem::exists(path/"arrival_companion_recovery.tsv")) {
            auto file=read(path,"arrival_companion_recovery.tsv");
            for (std::size_t donor=restored_count();donor<arrivals.size();++donor) {
                std::size_t row;
                int mask;
                if (!(file>>row>>mask) || row!=donor || mask < -1 || mask>15)
                    throw std::runtime_error("Invalid generated donor companion recovery sequence");
                arrivals[donor].companion_recovery=mask;
            }
            std::string extra;
            if (file>>extra || !file.eof()) throw std::runtime_error("Unexpected donor companion recovery row");
        }
        if (std::filesystem::exists(path/"arrival_lung_sides.tsv")) {
            auto file=read(path,"arrival_lung_sides.tsv");
            for (std::size_t donor=restored_count();donor<arrivals.size();++donor) {
                std::size_t row;
                int sides;
                auto& arrival=arrivals[donor];
                if (!(file>>row>>sides) || row!=donor || sides< -1 || sides>3 ||
                    (sides>=0 && (arrival.companion_recovery<0 ||
                     static_cast<bool>(arrival.companion_recovery&2)!=static_cast<bool>(sides))))
                    throw std::runtime_error("Invalid generated donor lung supply");
                arrival.lung_sides=sides;
            }
            std::string extra;
            if (file>>extra || !file.eof()) throw std::runtime_error("Unexpected donor lung supply row");
        }
        if (std::filesystem::exists(path/"kidney_pancreas_only.tsv")) {
            auto file=read(path,"kidney_pancreas_only.tsv");
            kidney_pancreas_only.resize(listings.size());
            for (int row;file>>row;) {
                if (row<0 || static_cast<std::size_t>(row)>=listings.size() || kidney_pancreas_only[row])
                    throw std::runtime_error("Invalid kidney-pancreas-only registration");
                kidney_pancreas_only[row]=true;
            }
            if (!file.eof()) throw std::runtime_error("Malformed kidney-pancreas-only registrations");
        }
        if (std::filesystem::exists(path/"live_kidney_pancreas.tsv")) {
            auto file=read(path,"live_kidney_pancreas.tsv");
            KidneyPancreasSettings settings{};
            if (!(file>>settings.continue_combined>>settings.program_reply_after>>settings.patient_reply_after>>
                settings.program_proceed>>settings.patient_accept) ||
                settings.program_reply_after<1 || settings.program_reply_after>hour || settings.patient_reply_after<1 ||
                settings.patient_reply_after>hour || !std::isfinite(settings.program_proceed) ||
                !std::isfinite(settings.patient_accept) || settings.program_proceed<0 || settings.program_proceed>1 ||
                settings.patient_accept<0 || settings.patient_accept>1)
                throw std::runtime_error("Invalid live kidney-pancreas response settings");
            live_kidney_pancreas=settings;
            if (kidney_pancreas_only.empty()) kidney_pancreas_only.resize(listings.size());
            int row, qualified, active;
            Time since;
            std::set<int> supplied;
            while (file>>row) {
                if (!(file>>qualified>>since>>active) || row<0 || static_cast<std::size_t>(row)>=listings.size() ||
                    active< -1 || active>1 || (listings[row].listed<=0)!=(active==-1) ||
                    (active>=0 && listings[row].active_override>=0 && active!=listings[row].active_override) ||
                    !supplied.insert(row).second)
                    throw std::runtime_error("Invalid live kidney-pancreas registration");
                kidney_pancreas_only[row]=true;
                if (active>=0) listings[row].active_override=active;
                kidney_pancreas_registrations.push_back({row,read_credit_start(qualified,since,1095*day)});
            }
            if (!file.eof()) throw std::runtime_error("Malformed live kidney-pancreas registrations");
        }
        if (std::filesystem::exists(path/"joint_pancreas_release.tsv")) {
            if (!live_kidney_pancreas) throw std::runtime_error("Joint pancreas release needs live pancreas settings");
            auto file=read(path,"joint_pancreas_release.tsv");
            std::string route, extra;
            if (!(file>>route) || route!="continue_original" || file>>extra)
                throw std::runtime_error("Invalid joint kidney-pancreas release route");
            live_kidney_pancreas->continue_original_on_joint_release=true;
        }
        if (std::filesystem::exists(path/"isolated_pancreas.tsv")) {
            if (!live_kidney_pancreas) throw std::runtime_error("Isolated pancreas entries need live pancreas settings");
            auto file=read(path,"isolated_pancreas.tsv");
            IsolatedPancreasRegistration entry{};
            while (file>>entry.profile) {
                if (!(file>>entry.islet>>entry.listed>>entry.active_from>>entry.inactive_from) ||
                    entry.profile<0 || static_cast<std::size_t>(entry.profile)>=data.candidates.size() ||
                    entry.listed<-120LL*366*day || entry.listed>entry.active_from || entry.active_from>=entry.inactive_from)
                    throw std::runtime_error("Invalid isolated pancreas or islet registration");
                isolated_pancreas_registrations.push_back(entry);
            }
            if (!file.eof()) throw std::runtime_error("Malformed isolated pancreas registrations");
        }
        if (std::filesystem::exists(path/"zero_mismatch_pancreas.tsv")) {
            if (!live_kidney_pancreas)
                throw std::runtime_error("Zero-mismatch pancreas allocation needs a live pancreas match");
            auto file=read(path,"zero_mismatch_pancreas.tsv");
            for (int row;file>>row;) {
                Time procured;
                if (!(file>>procured) || row<restored_count() || static_cast<std::size_t>(row)>=arrivals.size() ||
                    procured<-366LL*day || procured>horizon+8*day || arrivals[row].companion_recovery<0 ||
                    !(arrivals[row].companion_recovery & companion_recovery_bit(CompanionOrgan::pancreas)) ||
                    !zero_mismatch_pancreas_procurement.emplace(row,procured).second)
                    throw std::runtime_error("Invalid zero-mismatch pancreas procurement");
            }
            if (!file.eof()) throw std::runtime_error("Malformed zero-mismatch pancreas procurement schedule");
        }
        if (std::filesystem::exists(path/"live_heart.tsv")) {
            auto file=read(path,"live_heart.tsv");
            if (!(file>>heart_program_delay>>heart_patient_delay>>heart_program_proceed>>heart_patient_accept) ||
                heart_program_delay<1 || heart_program_delay>hour || heart_patient_delay<1 ||
                heart_patient_delay>hour || !std::isfinite(heart_program_proceed) ||
                !std::isfinite(heart_patient_accept) || heart_program_proceed<0 || heart_program_proceed>1 ||
                heart_patient_accept<0 || heart_patient_accept>1)
                throw std::runtime_error("Invalid live heart response settings");
            std::unordered_map<int,std::size_t> profiles;
            int profile, listing, recipient, active;
            HeartStatusPeriod span{};
            while (file>>profile) {
                if (!(file>>listing>>recipient>>active>>span.start>>span.end>>span.credited
                          >>span.status>>span.renal_eligibility_confirmed) ||
                    profile<0 || static_cast<std::size_t>(profile)>=data.candidates.size() ||
                    listing<-1 || (listing>=0 && (static_cast<std::size_t>(listing)>=listings.size() ||
                                                   listings[listing].profile!=profile)) ||
                    recipient<0 || active< -1 || active>1 ||
                    (active>=0 && (listing<0 || listings[listing].listed<=0)) ||
                    span.status<1 || span.status>9 || span.start<-120LL*366*day ||
                    span.start>=span.end || span.credited<0 || span.credited>120LL*366*day ||
                    (span.renal_eligibility_confirmed && listing<0))
                    throw std::runtime_error("Invalid live heart registration");
                if (active>=0) {
                    if (listings[listing].active_override>=0 && listings[listing].active_override!=active)
                        throw std::runtime_error("Conflicting kidney listing activity for a live heart candidate");
                    listings[listing].active_override=active;
                }
                auto [entry, inserted]=profiles.emplace(profile,heart_registrations.size());
                if (inserted) heart_registrations.push_back({profile,listing,recipient,{}});
                auto& registration=heart_registrations[entry->second];
                if (registration.kidney_listing!=listing || registration.recipient!=recipient ||
                    (!registration.periods.empty() && registration.periods.back().end>span.start))
                    throw std::runtime_error("Overlapping or inconsistent live heart status periods");
                registration.periods.push_back(span);
            }
            if (!file.eof()) throw std::runtime_error("Malformed live heart registration");
            if (std::filesystem::exists(path/"heart_size_limits.tsv")) {
                auto sizes=read(path,"heart_size_limits.tsv");
                std::unordered_set<int> supplied;
                std::array<double,4> limits;
                for (int profile;sizes>>profile;) {
                    for (double& limit:limits) {
                        if (!(sizes>>limit) || !std::isfinite(limit) || limit<0 || limit>500)
                            throw std::runtime_error("Invalid heart donor size limit");
                    }
                    auto registration=profiles.find(profile);
                    if (registration==profiles.end() || !supplied.insert(profile).second || limits[0]>300 || limits[1]>300 ||
                        (limits[1]>0 && limits[0]>limits[1]) || (limits[3]>0 && limits[2]>limits[3]))
                        throw std::runtime_error("Invalid or repeated heart donor size limits");
                    heart_registrations[registration->second].size_limits=limits;
                }
                if (!sizes.eof()) throw std::runtime_error("Malformed heart size limits table");
            }
            if (std::filesystem::exists(path/"heart_kidney_responses.tsv")) {
                auto responses=read(path,"heart_kidney_responses.tsv");
                auto& rates=heart_kidney_responses.emplace();
                if (!(responses>>rates[0]>>rates[1]) || !std::ranges::all_of(rates,[](double rate) {
                    return std::isfinite(rate) && rate>=0 && rate<=1;
                }) || !(responses>>std::ws).eof())
                    throw std::runtime_error("Invalid heart–kidney response settings");
            }
            if (std::filesystem::exists(path/"linked_heart_entries.tsv")) {
                auto entries=read(path,"linked_heart_entries.tsv");
                std::unordered_set<int> scheduled;
                for (int profile,row_type;entries>>profile;) {
                    Time at;
                    auto found=profiles.find(profile);
                    if (!(entries>>row_type>>at) || found==profiles.end() || (row_type!=0 && row_type!=1) ||
                        at<=0 || at>=horizon || !scheduled.insert(profile).second)
                        throw std::runtime_error("Invalid conditional heart or kidney entry");
                    const int heart=static_cast<int>(found->second);
                    const auto& registration=heart_registrations[heart];
                    const int kidney=registration.kidney_listing;
                    if (kidney<0 || (row_type==1 && (listings[kidney].listed>=at || registration.periods.front().start<at)) ||
                        (row_type==0 && (listings[kidney].listed!=at || registration.periods.front().start>=at ||
                            !kidney_entries_after_heart.emplace(kidney,heart).second)))
                        throw std::runtime_error("A conditional entry needs an earlier linked registration");
                    if (row_type==1) heart_entries_after_kidney.emplace_back(heart,at);
                }
                if (!entries.eof()) throw std::runtime_error("Malformed conditional heart or kidney entries");
            }
        }
        if (std::filesystem::exists(path/"live_lung.tsv")) {
            auto file=read(path,"live_lung.tsv");
            if (!(file>>lung_program_delay>>lung_patient_delay>>lung_program_proceed>>lung_patient_accept) ||
                lung_program_delay<1 || lung_program_delay>hour || lung_patient_delay<1 ||
                lung_patient_delay>hour || !std::isfinite(lung_program_proceed) ||
                !std::isfinite(lung_patient_accept) || lung_program_proceed<0 || lung_program_proceed>1 ||
                lung_patient_accept<0 || lung_patient_accept>1)
                throw std::runtime_error("Invalid live lung response settings");
            std::unordered_map<int,std::size_t> profiles;
            int profile, listing, recipient, active, preferences;
            Time listed;
            bool pediatric, prior;
            LungStatusPeriod span{};
            while (file>>profile) {
                if (!(file>>listing>>recipient>>active>>listed>>pediatric>>prior>>preferences
                          >>span.start>>span.end>>span.non_distance_points>>span.renal_eligibility_confirmed
                          >>span.intended_incompatible) ||
                    profile<0 || static_cast<std::size_t>(profile)>=data.candidates.size() ||
                    listing<-1 || (listing>=0 && (static_cast<std::size_t>(listing)>=listings.size() ||
                                                   listings[listing].profile!=profile || pancreas_only(listing))) ||
                    recipient<0 || active< -1 || active>1 ||
                    (active>=0 && (listing<0 || listings[listing].listed<=0)) || preferences<1 || preferences>7 ||
                    listed<-120LL*366*day || span.start<listed || span.start>=span.end ||
                    !std::isfinite(span.non_distance_points) || span.non_distance_points<0 ||
                    span.non_distance_points>56.66660001 ||
                    (span.renal_eligibility_confirmed && listing<0) || (span.intended_incompatible && !pediatric))
                    throw std::runtime_error("Invalid live lung registration");
                if (active>=0) {
                    if (listings[listing].active_override>=0 && listings[listing].active_override!=active)
                        throw std::runtime_error("Conflicting kidney listing activity for a live lung candidate");
                    listings[listing].active_override=active;
                }
                auto [entry,inserted]=profiles.emplace(profile,lung_registrations.size());
                if (inserted) lung_registrations.push_back({profile,listing,recipient,preferences,listed,pediatric,prior,{}});
                auto& registration=lung_registrations[entry->second];
                if (registration.kidney_listing!=listing || registration.recipient!=recipient ||
                    registration.acceptable_lungs!=preferences || registration.listed!=listed ||
                    registration.pediatric_at_listing!=pediatric || registration.prior_living_donor!=prior ||
                    (!registration.periods.empty() && registration.periods.back().end>span.start))
                    throw std::runtime_error("Overlapping or inconsistent live lung status periods");
                registration.periods.push_back(span);
            }
            if (!file.eof()) throw std::runtime_error("Malformed live lung registration");
        }
        if (std::filesystem::exists(path/"live_liver.tsv")) {
            auto file=read(path,"live_liver.tsv");
            if (!(file>>liver_program_delay>>liver_patient_delay>>liver_program_proceed>>liver_patient_accept
                      >>discretionary_liver_kidney) ||
                liver_program_delay<1 || liver_program_delay>hour || liver_patient_delay<1 ||
                liver_patient_delay>hour || !std::isfinite(liver_program_proceed) ||
                !std::isfinite(liver_patient_accept) || liver_program_proceed<0 || liver_program_proceed>1 ||
                liver_patient_accept<0 || liver_patient_accept>1)
                throw std::runtime_error("Invalid live liver response settings");
            std::unordered_map<int,std::size_t> profiles;
            int profile,listing,recipient,active,territory,status;
            Time listed,turns_twelve;
            bool pediatric;
            LiverStatusPeriod span{};
            while (file>>profile) {
                if (!(file>>listing>>recipient>>active>>listed>>turns_twelve>>territory>>pediatric
                      >>span.start>>span.end>>span.score_wait>>span.total_wait>>span.score>>status
                      >>span.diagnosis_points>>span.exception>>span.renal_eligibility_confirmed>>span.accepts_incompatible) ||
                    profile<0 || static_cast<std::size_t>(profile)>=data.candidates.size() ||
                    listing<-1 || (listing>=0 && (static_cast<std::size_t>(listing)>=listings.size() ||
                                                   listings[listing].profile!=profile || pancreas_only(listing))) ||
                    recipient<0 || active< -1 || active>1 ||
                    (active>=0 && (listing<0 || listings[listing].listed<=0)) ||
                    status<0 || status>4 || territory<0 || territory>2 ||
                    listed<-120LL*366*day || turns_twelve< -120LL*366*day || turns_twelve>12*366*day ||
                    span.start<listed || span.start>=span.end || span.score_wait<0 || span.score_wait>120LL*366*day ||
                    span.total_wait<0 || span.total_wait>120LL*366*day || (span.renal_eligibility_confirmed && listing<0))
                    throw std::runtime_error("Invalid live liver registration");
                span.status=static_cast<LiverStatus>(status);
                if ((span.urgent() && (span.score!=0 || span.exception)) ||
                    (!span.urgent() && (span.score<6 || span.score>40)) ||
                    (span.diagnosis_points!=0 && (span.status!=LiverStatus::status_1b ||
                                                 (span.diagnosis_points!=5 && span.diagnosis_points!=15))))
                    throw std::runtime_error("Invalid liver allocation score or status points");
                if (active>=0) {
                    if (listings[listing].active_override>=0 && listings[listing].active_override!=active)
                        throw std::runtime_error("Conflicting kidney listing activity for a live liver candidate");
                    listings[listing].active_override=active;
                }
                auto [entry,inserted]=profiles.emplace(profile,liver_registrations.size());
                const auto island=static_cast<LiverTerritory>(territory);
                if (inserted) liver_registrations.push_back({profile,listing,recipient,listed,turns_twelve,island,pediatric,{}});
                auto& registration=liver_registrations[entry->second];
                if (registration.kidney_listing!=listing || registration.recipient!=recipient || registration.listed!=listed ||
                    registration.turns_twelve!=turns_twelve || registration.territory!=island ||
                    registration.pediatric_at_listing!=pediatric ||
                    (!registration.periods.empty() && registration.periods.back().end>span.start))
                    throw std::runtime_error("Overlapping or inconsistent live liver status periods");
                registration.periods.push_back(span);
            }
            if (!file.eof()) throw std::runtime_error("Malformed live liver registration");
        }
        if (std::filesystem::exists(path/"split_liver_candidates.tsv")) {
            auto file=read(path,"split_liver_candidates.tsv");
            std::unordered_set<int> profiles;
            for (const auto& entry:liver_registrations) profiles.insert(entry.profile);
            for (int profile;file>>profile;) {
                bool suitable;
                if (!(file>>suitable) || !profiles.contains(profile) ||
                    !liver_remainder_willing.emplace(profile,suitable).second)
                    throw std::runtime_error("Invalid liver segment candidate");
            }
            if (!file.eof()) throw std::runtime_error("Malformed liver segment candidate");
        }
        if (std::filesystem::exists(path/"liver_followup.tsv")) {
            auto file=read(path,"liver_followup.tsv");
            std::unordered_map<int,int> profiles;
            for (std::size_t i=0;i<liver_registrations.size();++i) profiles.emplace(liver_registrations[i].profile,i);
            int profile, days;
            Time implant;
            bool conditional;
            while (file>>profile) {
                if (!(file>>implant>>conditional>>days) || !profiles.contains(profile) || implant<0 || implant>7*day ||
                    days<1 || days>733)
                    throw std::runtime_error("Invalid liver transplant follow-up plan");
                const int registration=profiles.at(profile);
                const auto listing=liver_registrations[registration].kidney_listing;
                if (listing<0 || (conditional && (listings[listing].listed<=0 || !conditional_kidney_listings.insert(listing).second)))
                    throw std::runtime_error("Liver follow-up needs a linked kidney registration");
                if (conditional) listings[listing].credit_start=zero_waiting_credit;
                LiverFollowup plan{implant,conditional,{}};
                for (int i=0;i<days;++i) {
                    LiverFollowupDay date{};
                    int periods;
                    if (!(file>>date.start>>date.end>>date.new_kidney_listing>>periods) ||
                        (i==0 ? date.start>0 || date.start<=-2*day : date.start!=plan.days.back().end) ||
                        date.end<=date.start || date.end-date.start>2*day || periods<0 || periods>366 ||
                        (date.new_kidney_listing!=-1 && (!conditional || date.new_kidney_listing<date.end ||
                                                          date.new_kidney_listing>=horizon)))
                        throw std::runtime_error("Invalid transplant date or conditional kidney registration");
                    for (int j=0;j<periods;++j) {
                        Time start,end;
                        if (!(file>>start>>end) || start<date.end || end<=start || end>horizon ||
                            (conditional && (date.new_kidney_listing<0 || start<date.new_kidney_listing)) ||
                            (j>0 && start<=date.priority.back().second))
                            throw std::runtime_error("Invalid simulated kidney safety-net window");
                        date.priority.emplace_back(start,end);
                    }
                    plan.days.push_back(std::move(date));
                }
                if (plan.days.back().end<=horizon || !liver_followup.emplace(registration,std::move(plan)).second)
                    throw std::runtime_error("Incomplete calendar or duplicate liver follow-up plan");
            }
            if (!file.eof()) throw std::runtime_error("Malformed liver transplant follow-up plan");
        }
        if (std::filesystem::exists(path/"split_liver_plans.tsv")) {
            auto file=read(path,"split_liver_plans.tsv");
            std::unordered_set<int> profiles;
            for (const auto& entry:liver_registrations) profiles.insert(entry.profile);
            for (int i;file>>i;) {
                int profile,vasopressors;
                Time procurement;
                double enzymes;
                if (!(file>>profile>>procurement>>vasopressors>>enzymes) ||
                    i<restored_count() || static_cast<std::size_t>(i)>=arrivals.size() || !profiles.contains(profile) ||
                    arrivals[i].companion_recovery<0 || !(arrivals[i].companion_recovery&4) ||
                    procurement<arrivals[i].arrival || procurement>arrivals[i].clamp ||
                    vasopressors<0 || vasopressors>1 || !std::isfinite(enzymes) || enzymes<0 || enzymes>3 ||
                    donor_profiles[i].age_months<0 || donor_profiles[i].age_months>=40*12 ||
                    !(donor_profiles[i].bmi>0 && donor_profiles[i].bmi<=28) ||
                    !split_liver_plans.emplace(i,SplitLiverPlan{profile,procurement}).second)
                    throw std::runtime_error("Invalid liver split plan or donor split potential");
            }
            if (!file.eof()) throw std::runtime_error("Malformed liver split plan");
        }
        if (std::filesystem::exists(path/"live_heart_lung.tsv")) {
            auto file=read(path,"live_heart_lung.tsv");
            std::unordered_map<int,int> heart_profiles,lung_profiles;
            for (std::size_t i=0;i<heart_registrations.size();++i) heart_profiles.emplace(heart_registrations[i].profile,i);
            for (std::size_t i=0;i<lung_registrations.size();++i) lung_profiles.emplace(lung_registrations[i].profile,i);
            for (int profile;file>>profile;) {
                auto heart=heart_profiles.find(profile),lung=lung_profiles.find(profile);
                if (heart==heart_profiles.end() || lung==lung_profiles.end() ||
                    heart_registrations[heart->second].kidney_listing!=lung_registrations[lung->second].kidney_listing ||
                    !heart_lung_registrations.emplace(profile,std::pair{heart->second,lung->second}).second)
                    throw std::runtime_error("Heart-lung matching needs one shared heart, lung and optional kidney listing profile");
            }
            if (!file.eof()) throw std::runtime_error("Malformed live heart-lung registration");
        }
        if (std::filesystem::exists(path/"live_thoracic_liver.tsv")) {
            auto file=read(path,"live_thoracic_liver.tsv");
            if (!(file>>prefer_lung_liver>>discretionary_thoracic_liver))
                throw std::runtime_error("Invalid thoracic–liver allocation settings");
            std::unordered_map<int,int> heart_profiles,lung_profiles,liver_profiles;
            for (std::size_t i=0;i<heart_registrations.size();++i) heart_profiles.emplace(heart_registrations[i].profile,i);
            for (std::size_t i=0;i<lung_registrations.size();++i) lung_profiles.emplace(lung_registrations[i].profile,i);
            for (std::size_t i=0;i<liver_registrations.size();++i) liver_profiles.emplace(liver_registrations[i].profile,i);
            for (int profile;file>>profile;) {
                int mask;
                if (!(file>>mask) || mask<1 || mask>3 || !liver_profiles.contains(profile) ||
                    ((mask&1) && !heart_profiles.contains(profile)) || ((mask&2) && !lung_profiles.contains(profile)) ||
                    (mask==3 && !heart_lung_registrations.contains(profile)))
                    throw std::runtime_error("Thoracic–liver matching needs linked live registrations for each organ");
                const int liver=liver_profiles.at(profile);
                const int heart=mask&1 ? heart_profiles.at(profile) : -1;
                const int lung=mask&2 ? lung_profiles.at(profile) : -1;
                const int listing=liver_registrations[liver].kidney_listing;
                if ((heart>=0 && heart_registrations[heart].kidney_listing!=listing) ||
                    (lung>=0 && lung_registrations[lung].kidney_listing!=listing) ||
                    !thoracic_liver_registrations.emplace(profile,ThoracicLiverRegistration{heart,lung,liver}).second)
                    throw std::runtime_error("Thoracic–liver registrations must share one profile and kidney listing");
            }
            if (!file.eof()) throw std::runtime_error("Malformed thoracic–liver registration");
        }
        combined_offers=read_combined_offers(path,arrivals.size(),listings.size(),data.center_location.size(),restored_count());
        if (std::filesystem::exists(path/"paired_kidney_biopsy_reports.tsv")) {
            auto file=read(path,"paired_kidney_biopsy_reports.tsv");
            std::unordered_set<int> reported;
            for (std::string line;std::getline(file,line);) {
                std::istringstream row(line);
                if ((row>>std::ws).eof()) continue;
                PairedBiopsyReport report{};
                if (!(row>>report.donor>>report.second>>report.left_difficulty_probability) ||
                    report.donor<restored_count() || static_cast<std::size_t>(report.donor)>=arrivals.size() ||
                    report.second<arrivals[report.donor].arrival || report.second>horizon ||
                    !std::isfinite(report.left_difficulty_probability) || report.left_difficulty_probability<0 ||
                    report.left_difficulty_probability>1 || !reported.insert(report.donor).second)
                    throw std::runtime_error("Invalid paired kidney biopsy report");
                if (!(row>>std::ws).eof()) {
                    double difference;
                    if (!(row>>difference) || !std::isfinite(difference) || std::abs(difference)>100 ||
                        !(row>>std::ws).eof()) throw std::runtime_error("Invalid kidney biopsy difference");
                    report.scar_difference=difference;
                }
                paired_biopsy_reports.push_back(report);
            }
            if (!file.eof()) throw std::runtime_error("Malformed paired kidney biopsy reports");
        }
        if (std::filesystem::exists(path/"positive_hepatitis_results.tsv") ||
            std::filesystem::exists(path/"positive_hiv_results.tsv")) {
            std::map<std::pair<Time,int>,unsigned> results;
            std::unordered_map<int,unsigned> seen;
            const auto record=[&](int donor,Time second,int marker) {
                if (donor<0 || static_cast<std::size_t>(donor)>=arrivals.size() ||
                    second<std::max<Time>(0,arrivals[donor].arrival) || second>=horizon)
                    throw std::runtime_error("Invalid positive donor result event");
                if (donor_profiles[donor].marks[marker] || (seen[donor] & (1u<<marker)))
                    throw std::runtime_error("A donor result event requires a newly positive marker");
                if (combined_offers.contains(donor) || (donor<restored_count() && restored(donor).other_match))
                    throw std::runtime_error("A positive donor result event requires a kidney-alone allocation with a known match origin");
                seen[donor]|=1u<<marker;
                results[{second,donor}]|=1u<<marker;
            };
            int donor, marker;
            Time second;
            if (std::filesystem::exists(path/"positive_hepatitis_results.tsv")) {
                auto file=read(path,"positive_hepatitis_results.tsv");
                while (file>>donor) {
                    if (!(file>>second>>marker) || marker<0 || marker>=4)
                        throw std::runtime_error("Invalid positive hepatitis result event");
                    record(donor,second,marker);
                }
                if (!file.eof()) throw std::runtime_error("Malformed positive hepatitis result events");
            }
            if (std::filesystem::exists(path/"positive_hiv_results.tsv")) {
                auto file=read(path,"positive_hiv_results.tsv");
                while (file>>donor) {
                    if (!(file>>second)) throw std::runtime_error("Invalid positive HIV result event");
                    record(donor,second,hiv_donor_marker);
                }
                if (!file.eof()) throw std::runtime_error("Malformed positive HIV result events");
            }
            for (const auto& [key,mask]:results) positive_donor_results.push_back({key.second,key.first,mask});
        }
        if (std::filesystem::exists(path/"hepatitis_hospital_replies.tsv")) {
            auto file=read(path,"hepatitis_hospital_replies.tsv");
            int donor, sides, accept;
            Time receipt, delay;
            while (file>>donor) {
                if (!(file>>receipt>>sides>>delay>>accept) || sides<1 || sides>3 ||
                    delay<0 || delay>hepatitis_reply_window || (accept!=0 && accept!=1))
                    throw std::runtime_error("Invalid hepatitis hospital reply");
                const auto key=std::pair{receipt,donor};
                auto result=std::lower_bound(positive_donor_results.begin(),positive_donor_results.end(),key,
                    [](const auto& row,const auto& target) { return std::pair{row.second,row.donor}<target; });
                if (result==positive_donor_results.end() || std::pair{result->second,result->donor}!=key ||
                    !(result->mask & ((1u<<hiv_donor_marker)-1)) ||
                    result->replies[sides])
                    throw std::runtime_error("A hepatitis hospital reply needs a unique result and side selection");
                result->replies[sides]=HepatitisReply{delay,accept==1};
            }
            if (!file.eof()) throw std::runtime_error("Malformed hepatitis hospital replies");
        }
        std::set<std::tuple<int,int,int,Time>> documented_releases_seen;
        for (const auto* name:{"hla_discrepancies.tsv","kidney_test_releases.tsv"}) {
            if (!std::filesystem::exists(path/name)) continue;
            const bool hla=std::string_view{name}=="hla_discrepancies.tsv";
            auto file=read(path,name);
            int donor, listing, sides, fresh, typing;
            Time second;
            while (file>>donor) {
                if (!(file>>second>>listing>>sides>>fresh>>typing) ||
                    donor<0 || static_cast<std::size_t>(donor)>=arrivals.size() ||
                    listing<0 || static_cast<std::size_t>(listing)>=listings.size() ||
                    second<std::max<Time>({0,arrivals[donor].arrival,listings[listing].listed}) || second>=horizon ||
                    sides<1 || sides>3 || (fresh!=0 && fresh!=1) ||
                    (hla ? typing< -1 || (typing>=0 && (!fresh || static_cast<std::size_t>(typing)>=data.donors.size()))
                         : typing!=715 && typing!=717) ||
                    !documented_releases_seen.emplace(donor,listing,sides,second).second)
                    throw std::runtime_error("Invalid or duplicate documented kidney release");
                const auto cause=hla ? DocumentedReleaseCause::hla :
                    (typing==715 ? DocumentedReleaseCause::biopsy : DocumentedReleaseCause::organ_specific_test);
                documented_kidney_releases.push_back({donor,listing,sides,second,fresh==1,hla ? typing : -1,cause});
            }
            if (!file.eof()) throw std::runtime_error("Malformed documented kidney release");
        }
        if (std::filesystem::exists(path/"kidney_returns.tsv")) {
            auto file=read(path,"kidney_returns.tsv");
            std::string line;
            while (std::getline(file,line)) {
                std::istringstream row(line);
                KidneyReturn plan{};
                int prior;
                if ((row>>std::ws).eof()) continue;
                if (!(row>>prior>>plan.listing>>plan.active>>plan.relist_after>>plan.qualify_after>>plan.reinstate_after
                      >>plan.reinstated_epts)) throw std::runtime_error("Malformed kidney waiting-list return");
                if (!(row>>std::ws).eof()) {
                    int epts;
                    if (!(row>>epts) || epts< -1 || epts>100 || !(row>>std::ws).eof())
                        throw std::runtime_error("Invalid sampled EPTS on kidney return");
                    plan.sampled_epts=epts;
                }
                if (prior<0 || plan.listing<=prior ||
                    static_cast<std::size_t>(plan.listing)>=listings.size() || listings[prior].person!=listings[plan.listing].person ||
                    listings[prior].person==focal || listings[plan.listing].listed!=1 ||
                    data.candidates[listings[prior].profile].abo!=data.candidates[listings[plan.listing].profile].abo ||
                    (plan.active!=0 && plan.active!=1) || plan.relist_after<1 || plan.relist_after>max_market_days*day ||
                    plan.qualify_after< -1 || plan.qualify_after==0 || plan.qualify_after>max_market_days*day ||
                    plan.reinstate_after< -1 || plan.reinstate_after>max_market_days*day ||
                    (plan.reinstate_after>=0 && plan.reinstate_after<plan.relist_after) ||
                    plan.reinstated_epts< -1 || plan.reinstated_epts>100 ||
                    (plan.reinstate_after<0 && plan.reinstated_epts>=0) ||
                    (plan.sampled_epts && (plan.reinstate_after>=0 || plan.relist_after>365*day ||
                                          listings[prior].profile!=listings[plan.listing].profile)) ||
                    planned_registrations.contains(plan.listing) || conditional_kidney_listings.contains(plan.listing) ||
                    !return_listings.insert(plan.listing).second || !kidney_returns.emplace(prior,plan).second)
                    throw std::runtime_error("Invalid or duplicate kidney waiting-list return");
            }
            if (!file.eof()) throw std::runtime_error("Malformed kidney waiting-list returns");
        }
        for (const auto& [run,offers]:combined_offers) {
            const auto& d=donor_profiles[run];
            const int recovered=arrivals[run].sides ? arrivals[run].sides : d.sides;
            if (recovered==3 && kidney_donor_weight(run)>0 && kidney_donor_weight(run)<18)
                throw std::runtime_error("A combined-kidney offer cannot separate an en bloc pair");
            for (const auto& offer:offers) {
                if (offer.organ==CompanionOrgan::heart && !heart_registrations.empty())
                    throw std::runtime_error("Use live heart registrations or supplied heart offers");
                if (offer.organ==CompanionOrgan::lung && !lung_registrations.empty())
                    throw std::runtime_error("Use live lung registrations or supplied lung offers");
                if (offer.organ==CompanionOrgan::liver && !liver_registrations.empty())
                    throw std::runtime_error("Use live liver registrations or supplied liver offers");
                if (!(recovered & (1<<offer.side)) || data.candidates[listings[offer.listing].profile].center!=offer.center)
                    throw std::runtime_error("A combined-kidney offer needs a recovered side and a kidney registration at the same program");
                if (pancreas_only(offer.listing) && offer.organ!=CompanionOrgan::pancreas)
                    throw std::runtime_error("A kidney-pancreas-only registration requires a pancreas");
                if (live_kidney_pancreas && offer.organ==CompanionOrgan::pancreas)
                    throw std::runtime_error("Use either live kidney-pancreas ranking or supplied pancreas matches");
                const int companion=arrivals[run].companion_recovery;
                if (companion>=0 && !(companion&companion_recovery_bit(offer.organ)))
                    throw std::runtime_error("A combined offer requires the companion organ on that donor");
            }
        }
    }

    void use_generated_listing_programs(const Path& path,Library& data) {
        if (!std::filesystem::exists(path/"generated_listing_programs.tsv")) return;
        std::vector<int> generated;
        for (int i=0;i<static_cast<int>(listings.size());++i) {
            if (listings[i].listed>0 && !planned_registrations.contains(i) &&
                !conditional_kidney_listings.contains(i) && !return_listings.contains(i)) generated.push_back(i);
        }
        auto assignments=read(path,"generated_listing_programs.tsv");
        std::map<std::pair<int,int>,int> profiles;
        int row,center,previous=-1;
        while (assignments>>row) {
            if (!(assignments>>center) || row<=previous || static_cast<std::size_t>(row)>=generated.size() ||
                center<0 || static_cast<std::size_t>(center)>=data.center_location.size() ||
                !data.center_has_location[center] || data.center_varies[center])
                throw std::runtime_error("Invalid generated listing program assignment");
            auto& listing=listings[generated[row]];
            if (listing.person==focal || static_cast<std::size_t>(listing.profile)>=data.antigen_columns)
                throw std::runtime_error("Generated program assignment requires a sampled candidate profile");
            const auto& candidate=data.candidates[listing.profile];
            if (candidate.center!=center) {
                auto [slot,inserted]=profiles.try_emplace({listing.profile,center},-1);
                if (inserted) {
                    const int opo=data.center_organizations[center];
                    slot->second=data.assign_program(listing.profile,center,opo>=0 ? opo : candidate.opo,data.center_location[center]);
                }
                listing.program_profile=slot->second;
            }
            previous=row;
        }
        if (!assignments.eof()) throw std::runtime_error("Malformed generated listing program assignments");
        for (const auto& [prior,plan]:kidney_returns) {
            if (plan.sampled_epts) listings[plan.listing].program_profile=listings[prior].program_profile;
        }
    }

    bool pancreas_only(int listing) const {
        return !kidney_pancreas_only.empty() && kidney_pancreas_only[listing];
    }

    bool is_index(int run) const { return run==0 && forecast.has_offer(); }
    int restored_count() const { return static_cast<int>(active_allocations.size())+forecast.has_offer(); }
    double kidney_donor_weight(int original) const {
        return arrivals[original].kidney_weight_kg.value_or(donor_profiles[original].weight_kg);
    }
    const RestoredAllocation& restored(int run) const {
        return is_index(run) ? static_cast<const RestoredAllocation&>(forecast) : active_allocations.at(run-forecast.has_offer());
    }
};

enum class Kind {
    exit_person, close_registration, focal_inactivity, change_status, register_patient, enter_linked_heart, documented_activity, kidney_return,
    qualify_returning_kidney_registration, reinstate_kidney_waiting_credit, qualify_generated_waiting_credit,
    waiting_credit_update, start_generated_dialysis,
    candidate_profile_update, candidate_cpra_update, refresh_candidate_eligibility, liver_implant, change_safety_net, liver_safety_net,
    change_non_a1_eligibility, waiting_time_transfer, generated_urgency, restore_market, donor_arrival, recovery_damage, paired_biopsy_report,
    positive_donor_result, documented_kidney_release, hepatitis_hospital_reply,
    reexecute_after_candidate_updates,
    range_reply, initial_reply, primary_reply, patient_reply, resume_acceptance, post_acceptance_check, crossmatch_done,
    rescue_program_reply, rescue_patient_reply,
    initial_deadline, primary_deadline, backup_withdrawal, team_available, primary_dispatch, primary_review_start,
    rescue_settle, ranked_batch_settle, ready, expire,
    organ_center_assistance, combined_open, combined_program_reply, combined_patient_reply, split_liver_handoff,
    out_of_sequence_review, timed_program_clearance, advance, backup_refill, priority_notice_wake, clamp_outreach_update, release, day_end,
    kidney_inventory_snapshot
};
struct Event {
    Time at; Kind kind;
    int owner, item = 0;
    std::uint64_t order;
    bool operator>(const Event& a) const {
        return std::tie(at,kind,order)>std::tie(a.at,a.kind,a.order);
    }
};
enum class Status { not_sent, awaiting, provisional, primary, hold, no, placed };
enum class Slot { absent, open, held, placed, expired, moved_to_new_match };
enum class KidneyProgress { before_primary, primary, actionable, accepted };
constexpr std::array kidney_progress_names{"before_primary","primary","actionable","accepted"};
enum class RankReach : std::size_t { noticed, interested, primary, patient, accepted, transplanted, count };
constexpr std::array rank_stage_names{"noticed","provisional_yes","primary","patient_called","accepted","transplanted"};
static_assert(rank_stage_names.size()==static_cast<std::size_t>(RankReach::count));
constexpr int cohort_eligible_before_tiers=-2, cohort_ranked=-1;
enum class EntrantProgress : unsigned { registered, initially_active, ranked, top_100, noticed, primary, patient_called,
                                        accepted, transplanted, count };
constexpr unsigned entrant_progress_bit(EntrantProgress stage) { return 1u<<static_cast<unsigned>(stage); }
enum class Exit { waiting, death, living, other, deceased_tx, too_sick };
enum class HoldRelease { recipient_exit, registration_closed, candidate_inactive, final_checks, hepatitis_review,
                         positive_hiv_result };
enum class MatchUpdate { none, hepatitis, hiv, candidate_information };
enum class EligibilityClosure { none, entry, hold };
enum class WaitForHold { none, ranking, program_ready, patient_ready };
enum class OfferRoute : std::uint8_t { local, national_direct, national_assistance };

OfferRoute kidney_offer_route(bool national,bool zero_abdr,bool priority_cpra) {
    if (!national) return OfferRoute::local;
    if (zero_abdr || priority_cpra) return OfferRoute::national_direct;
    return OfferRoute::national_assistance;
}

bool opo_selects_kidney_side(bool zero_abdr,int allocation_class,double ranking_kdpi) {
    // Policy 8.6.A refers to the 100% and within-circle 99% classes.
    const int class_99=ranking_kdpi<35 ? 8 : ranking_kdpi<=85 ? 7 : 6;
    return zero_abdr || (allocation_class>=1 && allocation_class<=4) ||
        allocation_class==class_99 || allocation_class==class_99+1;
}

struct RankEntry {
    int listing;
    bool dual, opo_selects_side;
    unsigned char filter_exclusions;
    OfferRoute route;
    double distance, points;
    Time urgency_seconds, tie;
};
struct RankTier {
    std::vector<RankEntry> entries;
    bool urgency_sort = false;
};

constexpr auto higher_points=[](const RankEntry& a,const RankEntry& b) {
    if (a.points!=b.points) return a.points>b.points;
    if (a.tie!=b.tie) return a.tie>b.tie;
    return a.listing<b.listing;
};

const std::vector<RankEntry>& order_rank_tier(RankTier& tier,std::vector<RankEntry>& scratch) {
    auto& entries=tier.entries;
    if (tier.urgency_sort) {
        std::sort(entries.begin(),entries.end(),[](const RankEntry& a,const RankEntry& b) {
            if (a.urgency_seconds!=b.urgency_seconds) return a.urgency_seconds>b.urgency_seconds;
            return higher_points(a,b);
        });
        return entries;
    }
    constexpr std::size_t buckets=256;
    const auto sort_direct=[&]() -> const std::vector<RankEntry>& {
        std::sort(entries.begin(),entries.end(),higher_points);
        return entries;
    };
    if (entries.size()>=1024) {
        double minimum=entries.front().points,maximum=minimum;
        for (const auto& entry:entries) {
            if (!std::isfinite(entry.points)) return sort_direct();
            minimum=std::min(minimum,entry.points);
            maximum=std::max(maximum,entry.points);
        }
        const double span=maximum-minimum;
        if (span>0 && std::isfinite(span)) {
            const double scale=std::min(64.,(buckets-1)/span);
            // Equal scores go to the same bucket. The exact score and both
            // tie-breakers still determine the order inside every bucket.
            const auto bucket=[maximum,scale](const RankEntry& entry) {
                return static_cast<std::size_t>(std::clamp((maximum-entry.points)*scale,0.,double(buckets-1)));
            };
            std::array<std::size_t,buckets> ends{};
            for (const auto& entry:entries) ++ends[bucket(entry)];
            const auto largest=*std::max_element(ends.begin(),ends.end());
            if (largest<=entries.size()-entries.size()/8) {
                std::exclusive_scan(ends.begin(),ends.end(),ends.begin(),std::size_t{0});
                scratch.resize(entries.size());
                for (const auto& entry:entries) scratch[ends[bucket(entry)]++]=entry;
                auto start=scratch.begin();
                for (auto end:ends) {
                    if (scratch.begin()+end-start>1) std::sort(start,scratch.begin()+end,higher_points);
                    start=scratch.begin()+end;
                }
                return scratch;
            }
        }
    }
    return sort_direct();
}

struct Offer {
    int listing;
    double distance;
    int rank;
    bool dual = false;
    OfferRoute route = OfferRoute::local;
    bool opo_selects_side = false;
    unsigned char filter_exclusions = 0;
    Status status = Status::not_sent;
    bool interest = false;
    bool initial_refused = false;
    WaitForHold waiting_for_hold = WaitForHold::none;
    int program_decision = -1, patient_decision = -1;
    CompanionOrgan combined = CompanionOrgan::none;
    unsigned char response_rank_group = 0;
    bool out_of_sequence = false;
    unsigned char first_notice_order = 0;
    unsigned char refused_sides = 0;
    signed char targeted_side = -1;
    bool targeted_difficult = false, targeted_without_initial_review = false;
    int targeted_attempt = 0;
};
struct RegistrationState {
    bool listed = false, active = false, ever_active = false, active_without_pause = false;
    bool combined_only = false;
    bool urgent_certified = false, transferred_safety_net = false;
    int switches = 0, active_position = -1, replaced_profile = -1;
    int kidney_primary_reviews = 0;
    std::optional<Time> activity_since;
    std::optional<bool> inactivity_reason;
    Time credit_start = prepared_waiting_credit;
    Time listed_at = 0;
    Time urgency_accrued = 0, urgency_since = -1;
    int return_epts = -1;
    int modeled_return_origin = -1;
    float modeled_return_age = -1;
    std::optional<ReportedCPRA> updated_cpra;
};
struct RegistrationClosureClock {
    Time updated = 0;
    double remaining = 0, rate = 0;
    int version = 0;
};
struct PersonState {
    Exit exit = Exit::waiting;
    bool started = false;
    int hold_run = -1, hold_side = -1;
    int kidney_reentries = 0;
    Time exit_at = -1;
    std::vector<int> registrations;
    bool busy() const { return hold_run>=0; }
};
struct ActivityExitClock {
    Time opened = 0, updated = 0, first_listed = 0;
    int age_band = 0, active_registrations = 0, medical_registrations = 0, version = 0;
    Exit next_cause = Exit::waiting;
    std::array<double,3> demand{};
    bool medically_inactive = false;
    std::optional<Time> medical_since, inactive_since;
    bool has_medical_inactivity() const { return medically_inactive || medical_registrations>0; }
    bool in_medical_exit_state() const { return active_registrations==0 && has_medical_inactivity(); }
};
struct Contact {
    int center;
    Time deadline;
    std::vector<int> rows;
    Time noticed_at;
    std::vector<int> range_rows{};
};
struct PrimaryOffer {
    int position = -1;
    Time deadline = 0;
    bool patient_reached = false;
    std::optional<std::uint64_t> deadline_order;
    int outcome_group = -1;
    double response_odds = 1.;
    std::optional<double> difficulty_odds;
    bool accelerated_refusal = false;
    Time refusal_bound = 0;
    bool program_proceeded = false;
    int reviewing_program = -1;
    Time opened_at = -1, start_review_at = -1;
    int side = -1, offered_sides = 0, accepted_sides = 0;
    bool batch_consent = false;
    bool passed_initial_interest = true;
    Time queued_at = -1, program_started_at = -1;
    int program_trace_center = -1;
    bool program_reported = false;
};
struct RankedBatch {
    std::map<int,PrimaryOffer> reviews;
    Time deadline, settle_at;
    bool waiting_for_confirmation=false;
};
enum class PrimaryOutcome { program_refused, patient_declined, program_deadline, patient_deadline,
                            candidate_unavailable, allocation_ended_before_contact, allocation_ended_after_contact,
                            accepted, count };
constexpr std::array primary_outcome_names{"program_refused","patient_declined","program_deadline","patient_deadline",
    "candidate_unavailable","allocation_ended_before_contact","allocation_ended_after_contact","accepted"};
using PrimaryOutcomes = std::array<int,static_cast<std::size_t>(PrimaryOutcome::count)>;
static_assert(std::tuple_size_v<PrimaryOutcomes> == primary_outcome_names.size());
constexpr std::array primary_rank_limits{30,100,500,1000,5000};
constexpr std::array kidney_slot_names{"absent","open","held","placed","expired","moved_to_new_match"};
constexpr std::size_t kidney_difficulty_groups=2;
struct PrimaryRankOutcomes {
    int opened = 0;
    int patient_called = 0;
    PrimaryOutcomes closed{};
};
struct AllocationCounts {
    int list_size = 0, joined_later = 0, noticed = 0, program_notices = 0, range_actions = 0, range_rows = 0;
    int primaries = 0, patients = 0, expired_initial = 0, expired_primary = 0, releases = 0, waves = 0;
    int releases_after_exit = 0, releases_after_registration_closed = 0, releases_at_final_check = 0, holds_at_allocation_stop = 0;
    int deferred_during_hold = 0, reconsidered_after_hold = 0;
    int withdrawn_backups = 0, actionable_offers = 0;
    int dual_entries = 0, dual_primary_calls = 0, dual_bypasses = 0, split_released_kidneys = 0;
    int organ_center_requests = 0, national_direct_primaries = 0, national_assisted_primaries = 0;
    int national_minimum_bypasses = 0, offer_filter_bypasses = 0;
    int combined_primary_offers = 0, combined_patient_offers = 0, combined_acceptances = 0;
    int combined_transplants = 0, combined_releases = 0;
    int heart_alone_assignments = 0;
    int joint_kidney_pancreas_releases = 0;
    int pancreas_alone_assignments = 0, islet_processing_assignments = 0, isolated_pancreas_reviews = 0;
    Time isolated_pancreas_assigned_at = -1;
    std::array<int,2> kidney_side_selections{}, left_kidney_selections{};
    std::uint64_t rank_hash = 0;
    Time first_primary_at = -1, first_acceptance_at = -1, first_transplant_at = -1;
    Time first_actionable_at = -1;
    std::array<PrimaryOutcomes,2> primary_outcomes{};

    void add_released_match(const AllocationCounts& run) {
        list_size+=run.list_size;
        joined_later+=run.joined_later;
        noticed+=run.noticed;
        program_notices+=run.program_notices;
        range_actions+=run.range_actions;
        range_rows+=run.range_rows;
        primaries+=run.primaries;
        patients+=run.patients;
        expired_initial+=run.expired_initial;
        expired_primary+=run.expired_primary;
        releases+=run.releases;
        releases_after_exit+=run.releases_after_exit;
        releases_after_registration_closed+=run.releases_after_registration_closed;
        releases_at_final_check+=run.releases_at_final_check;
        holds_at_allocation_stop+=run.holds_at_allocation_stop;
        deferred_during_hold+=run.deferred_during_hold;
        reconsidered_after_hold+=run.reconsidered_after_hold;
        waves+=run.waves;
        withdrawn_backups+=run.withdrawn_backups;
        actionable_offers+=run.actionable_offers;
        dual_entries+=run.dual_entries;
        dual_primary_calls+=run.dual_primary_calls;
        dual_bypasses+=run.dual_bypasses;
        split_released_kidneys+=run.split_released_kidneys;
        organ_center_requests+=run.organ_center_requests;
        national_direct_primaries+=run.national_direct_primaries;
        national_assisted_primaries+=run.national_assisted_primaries;
        national_minimum_bypasses+=run.national_minimum_bypasses;
        offer_filter_bypasses+=run.offer_filter_bypasses;
        combined_primary_offers+=run.combined_primary_offers;
        combined_patient_offers+=run.combined_patient_offers;
        combined_acceptances+=run.combined_acceptances;
        combined_transplants+=run.combined_transplants;
        combined_releases+=run.combined_releases;
        joint_kidney_pancreas_releases+=run.joint_kidney_pancreas_releases;
        pancreas_alone_assignments+=run.pancreas_alone_assignments;
        islet_processing_assignments+=run.islet_processing_assignments;
        isolated_pancreas_reviews+=run.isolated_pancreas_reviews;
        for (std::size_t actor=0;actor<kidney_side_selections.size();++actor) {
            kidney_side_selections[actor]+=run.kidney_side_selections[actor];
            left_kidney_selections[actor]+=run.left_kidney_selections[actor];
        }
        rank_hash=mix(rank_hash ^ run.rank_hash);
        const auto first=[](Time a,Time b) { return a<0 || (b>=0 && b<a) ? b : a; };
        first_primary_at=first(first_primary_at,run.first_primary_at);
        first_acceptance_at=first(first_acceptance_at,run.first_acceptance_at);
        first_transplant_at=first(first_transplant_at,run.first_transplant_at);
        first_actionable_at=first(first_actionable_at,run.first_actionable_at);
        isolated_pancreas_assigned_at=first(isolated_pancreas_assigned_at,run.isolated_pancreas_assigned_at);
        for (int side=0;side<2;++side)
            for (std::size_t i=0;i<primary_outcomes[side].size();++i)
                primary_outcomes[side][i]+=run.primary_outcomes[side][i];
    }
};
struct KidneyHandoff {
    Time available_at=0;
    int destination_profile=-1;
    bool trip_underway=false;
};
enum class KidneyTransportOrigin { restored, archive, supplied, handoff, same_hospital };
constexpr std::array kidney_transport_origins{"restored","archive","supplied","handoff","same_hospital"};
struct AcceptedKidneyClock {
    Time departure=0, check_in=0, final_check=0;
    int destination_profile=-1;
    int recorded_final_check=-1;
    bool final_check_passed=false;
    int transport_distance_nm=-1;
    KidneyTransportOrigin transport_origin=KidneyTransportOrigin::restored;
    bool active() const { return destination_profile>=0; }
};
struct HepatitisReview {
    int result, draft, sides;
    bool pending=true, check_due=false, transplant_due=false;
};
struct SplitLiverReview {
    int primary_center;
    Time procurement_start;
    std::vector<int> positions;
    std::vector<int> declined;
    std::size_t cursor = 0;
    int last_mandatory_rank = 0;
    bool hospital = false, hospital_started = false, remainder_assigned = false;
};

struct FirstAcceptanceFrontier {
    std::array<int,static_cast<std::size_t>(RankReach::patient)+1> deepest_rank{};
    int accepted_rank = 0;
    int higher_provisional = 0, higher_primary = 0, higher_awaiting = 0, higher_unnotified = 0;
    int higher_held_elsewhere = 0;
};

constexpr std::array provisional_rank_limits{100,499,1999};
enum class ProvisionalClosure { other, withdrawal, grouped_refusal };
struct ProvisionalProgress {
    int entered = 0, promoted = 0, withdrawn = 0, grouped_refused = 0, closed_unavailable = 0, closed_other = 0;
};
using ProvisionalProgressByRank = std::array<ProvisionalProgress,provisional_rank_limits.size()+1>;

struct Allocation : AllocationCounts {
    std::unique_ptr<ProvisionalProgressByRank> provisional_progress;
    std::unique_ptr<std::unordered_map<int,int>> earliest_program_refusal;
    FirstAcceptanceFrontier first_acceptance_frontier;
    std::unique_ptr<KidneyRescue> rescue;
    std::unique_ptr<RankedBatch> ranked_batch;
    SaveThreshold batch_threshold;
    Time expiry = 0, ready = 0;
    Time opened_at = 0;
    Time release_at = -1;
    Time release_anchor = -1;
    Time last_notice_wave_at = -1;
    Time last_single_notice_at = -1, priority_notice_wake = -1;
    int deepest_ordinary_notice = 0;
    int source_donor = -1, released_sides = 0, previous_run = -1, edition = 0;
    int typing_profile = -1;
    std::array<int,2> released_runs{-1,-1};
    double donor_interest_odds = 1, donor_program_odds = 1;
    bool finished = false, release_fixed = false, restored = false, en_bloc = false, restored_pair_hold = false;
    bool early_opening_scheduled = false;
    Time early_opening_at = -1;
    bool cold_final_attempted = false;
    Time cold_final_at = -1;
    bool organ_center_assisted = false, organ_center_pending = false;
    int released_assisted_sides = 0;
    MatchUpdate match_update=MatchUpdate::none;
    int sides_waiting_for_candidate_updates=0;
    bool invited_candidate_updates=false;
    std::optional<Location> ranking_origin;
    std::unique_ptr<std::unordered_set<int>> ranking_exclusions;
    int release_token = 0;
    int out_of_sequence_target = -1, out_of_sequence_attempts = 0;
    bool out_of_sequence_review_pending = false;
    std::array<int,static_cast<std::size_t>(RankReach::count)> highest_stage_rank{};
    std::array<int,static_cast<std::size_t>(RankReach::count)> highest_window_stage_rank{};
    std::array<bool,static_cast<std::size_t>(RankReach::count)> rank_stage_time_reported{};
    Time original_kidney_match_at = -1;
    int kidney_match_starts = 0;
    std::array<int,2> notice_count{}, deepest_notice{};
    int deepest_primary_after_acceptance = 0, deepest_patient_call_after_acceptance = 0;
    const std::vector<CombinedOffer>* combined_candidates = nullptr;
    bool combined_blocks_kidney = false;
    std::unique_ptr<std::vector<CombinedOffer>> live_combined_candidates;
    std::unique_ptr<std::vector<CombinedOffer>> remaining_pancreas_match;
    std::optional<Location> joint_release_hospital;
    std::vector<std::size_t> combined_order;
    std::size_t combined_cursor = 0;
    unsigned int combined_organs_committed = 0;
    Time combined_deadline = 0;
    int combined_offer_side = -1;
    int live_kidney_pancreas_ranked = 0;
    int live_heart_ranked = 0;
    int heart_size_excluded = 0, heart_kidney_at_match = 0;
    std::array<int,3> heart_kidney_offer_steps{};
    std::array<bool,4> live_offer_started{};
    bool live_companion_pair = false;
    int live_lung_ranked = 0, available_lungs = 0, offered_lungs = 0;
    bool live_heart_lung_offer = false;
    int offered_liver_registration = -1;
    std::size_t priority_lung_start = 0, priority_lung_end = 0, late_heart_end = 0;
    std::vector<std::size_t> priority_heart_lung_positions;
    std::vector<int> reviewed_heart_lung;
    int heart_lung_offers = 0, first_heart_lung_phase = 0;
    int heart_lung_assignments = 0, heart_lung_kidney_assignments = 0, heart_lung_sides = 0;
    int thoracic_liver_offers = 0, thoracic_liver_assignments = 0, thoracic_liver_kidney_assignments = 0;
    int thoracic_liver_mask = 0, thoracic_liver_lung_sides = 0;
    int lung_alone_assignments = 0, lung_kidney_assignments = 0;
    int lung_alone_sides = 0, lung_kidney_sides = 0;
    int live_liver_ranked = 0, last_mandatory_liver_rank = 0, liver_alone_assignments = 0, liver_kidney_assignments = 0;
    std::unique_ptr<SplitLiverReview> split_liver;
    int liver_segment_opo_offers = 0, liver_segment_hospital_offers = 0;
    int liver_segment_alone_assignments = 0, liver_segment_kidney_assignments = 0;
    bool isolated_pancreas_tried = false;
    std::optional<Time> pancreas_zero_deadline;
    std::size_t pancreas_zero_begin = 0;
    std::size_t pancreas_zero_end = 0;
    bool initial_pancreas_zero_review = false;
    int initial_pancreas_zero_offers = 0, pancreas_zero_deadline_skips = 0;
    bool pancreas_zero_split = false;
    bool kidney_only_list_started = false;
    std::array<Slot,2> slots{Slot::absent,Slot::absent};
    std::array<bool,2> primary_tried{};
    std::array<KidneyProgress,2> furthest{};
    int difficult_sides = 0;
    std::optional<double> kidney_scar_difference;
    int recovery_damage_sides = 0;
    std::array<PrimaryOffer,2> primary;
    std::array<int,2> holds{-1,-1};
    std::array<int,2> accepted_program{-1,-1};
    std::array<Time,2> accepted_at{-1,-1};
    std::array<AcceptedKidneyClock,2> accepted_clocks;
    std::vector<Offer> ranks;
    std::vector<int> provisional_positions;
    std::vector<Contact> contacts;
    std::unordered_set<int> centers;
    std::size_t front = 0, cursor = 0;
    int pending = 0, provisional = 0;
    std::string_view traced_queue_wait;
    int traced_waiting_rank = 0;

    std::array<int,2> distinct_released_matches() const {
        return {released_runs[0],released_runs[1]==released_runs[0] ? -1 : released_runs[1]};
    }
};
struct ProgramWork { int run, item; int rescue_wave=0; };
struct Program { int teams = 0; std::deque<ProgramWork> queue; };
struct PrimaryProgram { int active = 0; std::deque<ProgramWork> queue; };
struct Output {
    std::ofstream donors, daily, transplants, focal, events, forecast_offers, focal_status, planned_registrations, focal_closures;
    std::ofstream credit_updates, dialysis_starts, profile_updates, generated_qualification;
    std::ofstream kidney_progress, first_primary, primary_outcomes, primary_program_starts, primary_program_work;
    std::ofstream provisional_progress, ordinary_queue, kidney_side_stages;
    std::ofstream clamp_pending_notice;
    std::ofstream kidney_transport;
    std::ofstream liver_followup, linked_heart_entries, heart_offers;
    std::ofstream entrant_access, entrant_person_access;
    std::ofstream entrant_rank_coverage;
    std::ofstream rank_reach, out_of_sequence, primary_rank_outcomes, range_refusal_reach, kidney_side_decisions, cpra_updates;
    int rank_reach_calendar_days = 0;
    std::ofstream rank_stage_times;
    std::ofstream initial_responses, initial_contacts, final_responses;
    std::ofstream original_list_closure;
    int rank_stage_threshold = 0;
    std::ofstream original_rank_head;
    int original_rank_head_limit = 0;
    std::ofstream kidney_inventory;
    std::vector<Time> kidney_inventory_times;
    std::ofstream notice_progress, placed_notice_order, first_acceptance_frontier;
    std::ofstream out_of_sequence_consideration;
    std::ofstream recovery_damage, rescue_donors, early_opening, ranked_batches, cold_final_batches;
    std::ofstream medical_activity;
    std::ofstream kidney_weights;
    std::ofstream kidney_returns, waiting_transfers;
    bool trace_surgery_age;
    std::ofstream candidate_updates, registration_activity, released_kidney_assistance, urgency_events, urgency_ranks, paired_biopsies;
    explicit Output(const Path& folder,bool forecasting,bool trace_credit_updates=false,bool trace_dialysis_starts=false,
                    bool trace_profile_updates=false,bool staged_transplant_clock=false,bool trace_liver_followup=false,
                    bool trace_generated_qualification=false,bool trace_entrant_access=false,bool trace_kidney_returns=false,
                    bool trace_waiting_transfers=false,bool trace_registration_activity=false,bool trace_medical_exits=false,
                    bool trace_entrant_people=false,bool trace_rank_reach=false,int rank_reach_days=0,
                    bool trace_surgery_age=false)
        : trace_surgery_age(trace_surgery_age),directory(folder) {
        open(donors,"donors.csv");
        open(daily,"waitlist.csv");
        open(transplants,"transplants.csv");
        open(focal,"focal.csv");
        open(events,"focal_events.csv");
        donors << "scenario,donor,arrival,clamp,info_ready,kdpi,recovered,transplanted,expired,in_progress,"
                  "dcd,difficult_kidneys,ranked,ranked_new_registrations,rank_hash,candidate_notifications,program_notices,"
                  "distinct_programs,range_actions,range_rows,primary_calls,patient_calls,initial_timeouts,"
                  "primary_timeouts,releases,first_primary_at,first_acceptance_at,first_transplant_at,"
                  "withdrawn_backups,actionable_patient_offers,first_actionable_at,notice_waves,released_match_runs,"
                  "releases_after_recipient_exit,releases_at_final_check,holds_at_allocation_stop,"
                  "entries_deferred_during_patient_hold,entries_reconsidered_after_patient_hold,"
                  "releases_after_registration_closed,en_bloc,dual_entries,dual_primary_calls,dual_bypasses,"
                  "split_released_kidneys,paired_released_match_runs,organ_center_requests,"
                  "national_direct_primaries,national_assisted_primaries,program_kidney_side_choices,"
                  "program_left_kidney_choices,opo_kidney_side_choices,opo_left_kidney_choices,national_minimum_bypasses,"
                  "offer_filter_bypasses,combined_primary_offers,combined_patient_offers,combined_acceptances,"
                  "combined_transplants,combined_releases,companion_recovery_mask,live_kidney_pancreas_ranked,"
                  "isolated_pancreas_reviews,pancreas_alone_assignments,islet_processing_assignments,isolated_pancreas_assigned_at,"
                  "initial_pancreas_zero_offers,pancreas_zero_deadline_skips,pancreas_zero_split,"
                  "joint_kidney_pancreas_releases,live_heart_ranked,heart_alone_assignments,"
                  "live_lung_ranked,recovered_lung_sides,lung_alone_assignments,lung_kidney_assignments,"
                  "lung_alone_sides,lung_kidney_sides,live_liver_ranked,liver_alone_assignments,liver_kidney_assignments,"
                  "heart_lung_offers,first_heart_lung_phase,heart_lung_assignments,heart_lung_kidney_assignments,heart_lung_sides,"
                  "thoracic_liver_offers,thoracic_liver_assignments,thoracic_liver_kidney_assignments,"
                  "thoracic_liver_mask,thoracic_liver_lung_sides,liver_segment_opo_offers,liver_segment_hospital_offers,"
                  "liver_segment_alone_assignments,liver_segment_kidney_assignments\n";
        daily << "scenario,time,waiting_people,registrations,active_registrations,initial_people,"
                 "new_people,deceased_transplants,living_transplants,deaths,other_exits,activations,inactivations,"
                 "registrations_closed_while_still_listed";
        if (trace_kidney_returns) {
            daily << ",returning_people";
            open(kidney_returns,"kidney_returns.csv");
            kidney_returns << "scenario,second,person,prior_listing,listing,event,qualified_second,epts_percentile,source\n";
        }
        if (trace_medical_exits) daily << ",medically_too_sick_exits";
        daily << '\n';
        transplants << "scenario,donor,side,person,listing,matched_rank,center,kdpi,cpra,abo,age_at_listing,"
                       "waiting_seconds,distance_nm,absolute_second,after_arrival_seconds,after_clamp_seconds,"
                       "patient_acceptance_second";
        if (staged_transplant_clock) transplants << ",hospital_check_in_second,final_check_second";
        transplants << ",side_selection_authority,allocation_route";
        if (trace_surgery_age) transplants << ",age_at_transplant";
        transplants << '\n';
        focal << "scenario,person,exit,exit_at,ranked_after_first_choice,first_call_at,first_call_kdpi,"
                 "next_call_at,next_call_kdpi,best_later_kdpi,transplant_at,transplant_kdpi\n";
        events << "scenario,time,donor,event,listing,rank,kdpi\n";
        if (forecasting) {
            const int precision=std::numeric_limits<double>::max_digits10;
            donors << std::setprecision(precision);
            transplants << std::setprecision(precision);
            open(forecast_offers,"forecast_offers.csv");
            open(focal_status,"focal_status.csv");
            open(planned_registrations,"forecast_planned_registrations.csv");
            open(focal_closures,"forecast_registration_closures.csv");
            open(kidney_progress,"forecast_kidney_progress.csv");
            open(first_primary,"forecast_first_primary.csv");
            open(primary_outcomes,"forecast_primary_outcomes.csv");
            forecast_offers << std::setprecision(precision);
            forecast_offers << "scenario,time,donor,side,listing,center,rank,kdpi,dcd,donor_age_months,distance_nm,deadline,allocation_route\n";
            focal_status << "scenario,time,active,exit,held\n";
            planned_registrations << "scenario,time,person,profile,requested_active,applied\n";
            focal_closures << "scenario,time,profile,center\n";
            kidney_progress << "scenario,donor,side,difficult,furthest,disposition\n";
            first_primary << "scenario,donor,second,rank,prefix\n";
            primary_outcomes << "scenario,donor,side";
            for (auto name:primary_outcome_names) primary_outcomes << ',' << name;
            primary_outcomes << ",pending_program_review,pending_patient_reply\n";
        }
        if (trace_credit_updates) {
            open(credit_updates,"forecast_waiting_time_credit.csv");
            credit_updates << "scenario,profile,second,qualified_second,applied\n";
        }
        if (trace_dialysis_starts) {
            open(dialysis_starts,"generated_dialysis_events.csv");
            dialysis_starts << "scenario,person,second,still_listed\n";
        }
        if (trace_generated_qualification) {
            open(generated_qualification,"generated_waiting_qualification.csv");
            generated_qualification << "scenario,registration,second,still_listed\n";
        }
        if (trace_profile_updates) {
            open(profile_updates,"forecast_candidate_profile_updates.csv");
            profile_updates << "scenario,profile,replacement,second,applied,closed_entries,released_holds\n";
        }
        if (trace_waiting_transfers) {
            open(waiting_transfers,"forecast_waiting_time_transfers.csv");
            waiting_transfers << "scenario,earlier_profile,new_profile,second,applied,earlier_closed,earlier_credit_from,new_credit_from,safety_net\n";
        }
        if (trace_registration_activity) {
            open(registration_activity,"forecast_registration_activity.csv");
            registration_activity << "scenario,profile,second,active,applied,primary_reviews_closed,held_kidney_released\n";
        }
        if (trace_liver_followup) {
            open(liver_followup,"liver_followup.csv");
            liver_followup << "scenario,second,listing,event\n";
        }
        if (trace_entrant_access || trace_entrant_people) {
            open(entrant_access,"entrant_access.csv");
            open(entrant_rank_coverage,"entrant_rank_coverage.csv");
            entrant_access << "scenario,new_people,initially_active,ranked,ranked_top_100,noticed,primary,patient_called,"
                              "accepted,transplanted_on_original_list\n";
            entrant_rank_coverage << "scenario,band,rank_entries,noticed_entries\n";
        }
        if (trace_entrant_people) {
            open(entrant_person_access,"entrant_person_access.csv");
            entrant_person_access << "scenario,person,initially_active,ranked,ranked_top_100,noticed,primary,patient_called,"
                                     "accepted,transplanted_on_original_list\n";
        }
        if (trace_rank_reach) {
            rank_reach_calendar_days=rank_reach_days;
            open(rank_reach,"rank_reach.csv");
            rank_reach << "scenario,donor,ranked,noticed_rank,interested_rank,primary_rank,patient_rank,"
                          "accepted_rank,transplanted_rank,original_match_at,kidney_match_starts";
            if (rank_reach_calendar_days)
                rank_reach << ",window_noticed_rank,window_interested_rank,window_primary_rank,window_patient_rank,"
                              "window_accepted_rank,window_transplanted_rank";
            rank_reach << '\n';
        }
    }

    void open(std::ofstream& stream,const char* name) {
        auto path=directory/name;
        stream.open(path);
        if (!stream) throw std::runtime_error("Could not open output file "+path.string());
        files.emplace_back(&stream,std::move(path));
    }

    void finish() {
        for (const auto& [stream,path]:files) {
            stream->close();
            if (!*stream) throw std::runtime_error("Could not finish writing output file "+path.string());
        }
    }

private:
    Path directory;
    std::vector<std::pair<std::ofstream*,Path>> files;
};

class Market {
public:
    Market(const Library& library, const BackupWithdrawals& backups, const Schedule& schedule,
           const Scenario& scenario, Output& output, int& focal)
        : data(library), withdrawals(backups), schedule(schedule), policy(scenario), out(output), focal_person(focal),
          focal_rule(schedule.forecast.active() ? &schedule.forecast.rules.at(scenario.name) : nullptr),
          registrations(schedule.listings.size()), people(schedule.people),
          exit_clocks(schedule.activity_exit_rates ? schedule.people : 0),
          closure_clocks(schedule.registration_closure_rates ? schedule.listings.size() : 0),
          urgency_versions(schedule.generated_medical_urgency ? schedule.listings.size() : 0),
          allocations(schedule.arrivals.size()), programs(data.center_location.size()),
          primary_programs(schedule.primary_program_teams ? data.center_location.size() : 0),
          kidney_handoffs(schedule.post_acceptance_clock.active() ? schedule.arrivals.size() : 0),
          isolated_pancreas_assigned(schedule.isolated_pancreas_registrations.size()) {}

    void initialize() {
        if (!schedule.positive_donor_results.empty()) amended_donors=schedule.donor_profiles;
        if (out.entrant_access.is_open()) entrant_progress.resize(people.size());
        if (!schedule.liver_followup.empty()) {
            simulated_liver_priority.assign(registrations.size(),-1);
            followup_listings_by_person.resize(people.size());
        }
        for (int i=0; i<static_cast<int>(registrations.size()); ++i) {
            registrations[i].listed_at=schedule.listings[i].listed;
            if (!schedule.return_listings.empty() && schedule.return_listings.contains(i)) continue;
            auto plan = schedule.planned_registrations.find(i);
            if (plan!=schedule.planned_registrations.end() && !plan->second.contains(policy.name)) continue;
            if (!followup_listings_by_person.empty()) followup_listings_by_person[person(i)].push_back(i);
            if (!schedule.conditional_kidney_listings.empty() && schedule.conditional_kidney_listings.contains(i)) continue;
            add(std::max<Time>(schedule.listings[i].listed,0), Kind::register_patient, i);
        }
        for (const auto& [heart,at]:schedule.heart_entries_after_kidney) {
            pending_heart_entries.insert(heart);
            add(at,Kind::enter_linked_heart,heart);
        }
        for (int i=0;i<static_cast<int>(schedule.waiting_credit_updates.size());++i) {
            const auto& update=schedule.waiting_credit_updates[i];
            if (update.scenario==policy.name) add(update.second,Kind::waiting_credit_update,i);
        }
        for (int i=0;i<static_cast<int>(schedule.waiting_time_transfers.size());++i) {
            const auto& transfer=schedule.waiting_time_transfers[i];
            if (transfer.scenario==policy.name) add(transfer.second,Kind::waiting_time_transfer,i);
        }
        for (int i=0;i<static_cast<int>(schedule.registration_activity.size());++i) {
            const auto& event=schedule.registration_activity[i];
            if (event.scenario!=policy.name) continue;
            if (event.active<0) {
                if (documented_activity_until.empty()) documented_activity_until.resize(registrations.size());
                documented_activity_until[event.listing]=event.second;
            }
            add(event.second,Kind::documented_activity,i);
        }
        for (const auto& [person,second]:schedule.generated_dialysis_starts)
            add(second,Kind::start_generated_dialysis,person);
        for (const auto& [registration,second]:schedule.generated_waiting_qualification)
            add(second,Kind::qualify_generated_waiting_credit,registration);
        for (int i=0;i<static_cast<int>(schedule.candidate_profile_updates.size());++i) {
            const auto& update=schedule.candidate_profile_updates[i];
            if (update.scenario==policy.name) add(update.second,Kind::candidate_profile_update,i);
        }
        for (int i=0;i<static_cast<int>(schedule.candidate_cpra_updates.size());++i) {
            const auto& update=schedule.candidate_cpra_updates[i];
            if (update.scenario==policy.name) add(update.second,Kind::candidate_cpra_update,i);
        }
        for (bool nonliver:{false,true}) {
            const auto& all=nonliver ? schedule.nonliver_safety_net_windows : schedule.safety_net_windows;
            auto scenario=all.find(policy.name);
            if (scenario==all.end()) continue;
            auto& timeline=nonliver ? nonliver_safety_net : safety_net;
            timeline.assign(registrations.size(),-1);
            for (const auto& [row,windows]:scenario->second) {
                timeline[row]=0;
                for (const auto& [start,end]:windows) {
                    if (end==0) continue;
                    add(start,Kind::change_safety_net,row,nonliver ? 3 : 1);
                    add(end,Kind::change_safety_net,row,nonliver ? 2 : 0);
                }
            }
        }
        if (auto recorded=schedule.non_a1_windows.find(policy.name);recorded!=schedule.non_a1_windows.end()) {
            non_a1_state.assign(registrations.size(),-1);
            for (const auto& [row,windows]:recorded->second) {
                non_a1_state[row]=0;
                for (const auto& [start,end]:windows) {
                    if (end==0) continue;
                    add(start,Kind::change_non_a1_eligibility,row,1);
                    add(end,Kind::change_non_a1_eligibility,row);
                }
            }
        }
        if (focal_rule || schedule.restored_count() || !schedule.occupied_teams.empty()) add(0,Kind::restore_market,0);
        if (focal_rule && focal_rule->inactive_start_day) {
            add(focal_rule->inactive_start_day*day,Kind::focal_inactivity,focal_person,1);
            add(focal_rule->inactive_end_day*day,Kind::focal_inactivity,focal_person,0);
        }
        for (int i=schedule.restored_count(); i<static_cast<int>(schedule.arrivals.size()); ++i)
            add(schedule.arrivals[i].arrival,Kind::donor_arrival,i);
        for (int i=0;i<static_cast<int>(schedule.paired_biopsy_reports.size());++i)
            add(schedule.paired_biopsy_reports[i].second,Kind::paired_biopsy_report,i);
        for (int i=0;i<static_cast<int>(schedule.positive_donor_results.size());++i)
            add(schedule.positive_donor_results[i].second,Kind::positive_donor_result,i);
        for (int i=0;i<static_cast<int>(schedule.documented_kidney_releases.size());++i)
            add(schedule.documented_kidney_releases[i].second,Kind::documented_kidney_release,i);
        for (Time clock:out.kidney_inventory_times) add(clock,Kind::kidney_inventory_snapshot,0);
        for (Time clock=0; clock<schedule.horizon; clock+=day) add(clock,Kind::day_end,0);
        add(schedule.horizon,Kind::day_end,0);
    }

    Time next_time() const {
        return queue.empty() || queue.top().at>schedule.horizon
            ? std::numeric_limits<Time>::max() : queue.top().at;
    }

    void advance_through(Time deadline) {
        while (!queue.empty() && queue.top().at<=deadline) {
            Event e=queue.top();
            queue.pop();
            now=e.at;
            switch(e.kind) {
                case Kind::register_patient: register_patient(e.owner); break;
                case Kind::enter_linked_heart: enter_linked_heart(e.owner); break;
                case Kind::kidney_return: return_to_kidney_waitlist(e.owner); break;
                case Kind::qualify_returning_kidney_registration: update_return_credit(e.owner,false); break;
                case Kind::reinstate_kidney_waiting_credit: update_return_credit(e.owner,true); break;
                case Kind::qualify_generated_waiting_credit:
                    out.generated_qualification << policy.name << ',' << e.owner << ',' << now << ','
                                                << update_waiting_credit(e.owner,now) << '\n';
                    break;
                case Kind::waiting_credit_update: apply_waiting_credit(e.owner); break;
                case Kind::generated_urgency:
                    if (urgency_versions[e.owner]==e.item) certify_generated_urgency(e.owner,"during_active_wait");
                    break;
                case Kind::start_generated_dialysis: record_dialysis_start(e.owner); break;
                case Kind::candidate_profile_update: apply_candidate_profile(e.owner); break;
                case Kind::candidate_cpra_update: apply_candidate_cpra(e.owner); break;
                case Kind::refresh_candidate_eligibility: refresh_candidate_eligibility(e.owner); break;
                case Kind::change_non_a1_eligibility: change_non_a1_eligibility(e.owner,e.item!=0); break;
                case Kind::liver_implant: confirm_liver_transplant(e.owner); break;
                case Kind::change_safety_net: (e.item>=2 ? nonliver_safety_net : safety_net)[e.owner]=e.item&1; break;
                case Kind::liver_safety_net:
                    simulated_liver_priority[e.owner]=e.item;
                    if (registrations[e.owner].listed)
                        trace_liver_followup(e.owner,e.item ? "priority_on" : "priority_off");
                    break;
                case Kind::exit_person:
                    if (exit_clocks.empty()) {
                        constexpr int exit_count=5;
                        if (e.item/exit_count==people[e.owner].kidney_reentries)
                            exit_person(e.owner,static_cast<Exit>(e.item%exit_count));
                    }
                    else if (exit_clocks[e.owner].version==e.item) exit_person(e.owner,exit_clocks[e.owner].next_cause);
                    break;
                case Kind::change_status: change_status(e.owner); break;
                case Kind::documented_activity: apply_documented_activity(schedule.registration_activity[e.owner]); break;
                case Kind::focal_inactivity: set_focal_inactivity(e.item!=0); break;
                case Kind::close_registration:
                    if (closure_clocks[e.owner].version==e.item) close_registration(e.owner);
                    break;
                case Kind::waiting_time_transfer: apply_waiting_time_transfer(schedule.waiting_time_transfers[e.owner]); break;
                case Kind::day_end: save_day(); break;
                case Kind::kidney_inventory_snapshot: save_kidney_inventory(); break;
                case Kind::team_available: --programs[e.owner].teams; dispatch_program_work(e.owner); break;
                case Kind::primary_dispatch: dispatch_program_work(e.owner,true); break;
                case Kind::restore_market: restore_market(); break;
                case Kind::donor_arrival: open_run(e.owner); break;
                case Kind::recovery_damage: apply_recovery_damage(e.owner); break;
                case Kind::paired_biopsy_report: apply_biopsy_report(schedule.paired_biopsy_reports[e.owner]); break;
                case Kind::positive_donor_result: apply_positive_donor_result(e.owner); break;
                case Kind::documented_kidney_release: apply_documented_kidney_release(schedule.documented_kidney_releases[e.owner]); break;
                case Kind::hepatitis_hospital_reply: reply_to_hepatitis_result(e.owner,e.item); break;
                default: process_offer(e); break;
            }
        }
    }

    std::uint64_t finish_market() {
        save_donors();
        if (out.primary_program_work.is_open()) save_pending_primary_work();
        if (out.primary_rank_outcomes.is_open()) save_primary_rank_outcomes();
        if (!entrant_progress.empty()) save_entrant_access();
        const auto focal=focal_person>=0 ? people[focal_person].exit : Exit::waiting;
        const auto exit_at=focal_person>=0 ? people[focal_person].exit_at : -1;
        out.focal << policy.name << ',' << focal_person << ',' << static_cast<int>(focal)
                  << ',' << exit_at << ',' << focal_ranked_after_call << ',' << first_call << ','
                  << first_kdpi << ',' << next_call << ',' << next_kdpi << ',' << best_later_kdpi
                  << ',' << focal_tx << ',' << focal_kdpi << '\n';
        return serial-unqueued_primary_deadlines;
    }

    std::uint64_t run() {
        initialize();
        advance_through(schedule.horizon);
        return finish_market();
    }

    std::uint64_t run_with_credit_consumer(Market& consumer) {
        credit_consumer=&consumer;
        consumer.online_credits=true;
        initialize();
        consumer.initialize();
        while (true) {
            const Time at=std::min(next_time(),consumer.next_time());
            if (at==std::numeric_limits<Time>::max()) break;
            advance_through(at);
            consumer.advance_through(at);
        }
        if (consumer.rescue_contacts_spent>consumer.credits_earned)
            throw std::logic_error("Online rescue credit overdraft");
        return finish_market()+consumer.finish_market();
    }

private:
    const Library& data;
    const BackupWithdrawals& withdrawals;
    const Schedule& schedule;
    const Scenario& policy;
    Output& out;
    int& focal_person;
    const FocalRule* focal_rule;
    std::vector<RegistrationState> registrations;
    std::vector<Time> documented_activity_until;
    std::vector<std::int8_t> safety_net;
    std::vector<std::int8_t> nonliver_safety_net, simulated_liver_priority;
    std::vector<std::int8_t> non_a1_state;
    std::vector<std::vector<int>> followup_listings_by_person;
    std::vector<std::uint16_t> entrant_progress;
    std::array<std::array<std::uint64_t,2>,5> entrant_rank_coverage{};
    std::array<PrimaryRankOutcomes,(primary_rank_limits.size()+1)*kidney_slot_names.size()*kidney_difficulty_groups>
        primary_rank_outcomes{};
    std::array<std::vector<int>,blood.size()> active_by_blood;
    std::vector<PersonState> people;
    struct KidneyReturnHistory { Time transplant, prior_credit; };
    std::unordered_map<int,KidneyReturnHistory> kidney_return_history;
    std::unordered_map<int,Time> transfer_source_removals;
    int returning_people=0;
    std::vector<ActivityExitClock> exit_clocks;
    std::vector<RegistrationClosureClock> closure_clocks;
    std::vector<int> urgency_versions;
    std::deque<Allocation> allocations;
    std::vector<Donor> amended_donors;
    std::map<std::pair<int,int>,HepatitisReview> hepatitis_reviews;
    std::map<std::pair<int,int>,std::unordered_set<int>> failed_holders;
    std::unordered_map<int,std::unordered_map<int,int>> documented_refusals;
    std::unordered_map<int,std::vector<std::pair<int,int>>> waiting_for_hold;
    std::vector<RankTier> ranking;
    std::vector<RankEntry> rank_scratch;
    std::vector<Program> programs;
    std::vector<PrimaryProgram> primary_programs;
    std::vector<std::array<KidneyHandoff,2>> kidney_handoffs;
    std::vector<bool> isolated_pancreas_assigned;
    std::unordered_set<int> heart_recipients_assigned, pending_heart_entries;
    std::unordered_set<int> lung_recipients_assigned;
    std::unordered_set<int> liver_recipients_assigned;
    std::priority_queue<Event,std::vector<Event>,std::greater<Event>> queue;
    std::uint64_t serial=0;
    std::uint64_t unqueued_primary_deadlines=0;
    Time now=0;
    bool candidate_profiles_changed=false;
    bool focal_paused=false;
    int waiting_people=0, listed=0, active=0, initial_people=0, new_people=0, activations=0, inactivations=0, registration_closures=0;
    int focal_ranked_after_call=0, first_call_donor=-1, first_call_side=-1;
    Time first_call=-1, next_call=-1, focal_tx=-1;
    double first_kdpi=-1, next_kdpi=-1, best_later_kdpi=-1, focal_kdpi=-1;
    std::array<int,6> exits{};

    void add(Time at, Kind kind, int owner, int item=0) {
        if (at<now) throw std::logic_error("Attempted to schedule an event in the past");
        if (at<=schedule.horizon) queue.push({at,kind,owner,item,serial++});
    }
    int current_profile(int row) const {
        if (candidate_profiles_changed && registrations[row].replaced_profile>=0)
            return registrations[row].replaced_profile;
        const auto& listing=schedule.listings[row];
        return listing.program_profile<0 ? listing.profile : listing.program_profile;
    }
    const Candidate& candidate(int row) const { return data.candidates[current_profile(row)]; }
    static int waitlist_age_band(double age) { return (age>=18)+(age>=50)+(age>=65); }
    double registration_age(int row,const Candidate& c) const {
        const auto age=registrations[row].modeled_return_age;
        return age>=0 ? age : c.age;
    }
    double age_at_transplant(int row) const {
        constexpr double seconds_per_year=365.2425*day;
        auto age=registration_age(row,candidate(row));
        const auto& birthdays=schedule.listings[row].score_birthdays;
        if (birthdays) age=18+static_cast<double>(now-(*birthdays)[1])/seconds_per_year;
        else if (age>=0) age+=static_cast<double>(now-registrations[row].listed_at)/seconds_per_year;
        return std::isfinite(age) && age>=0 && age<=125 ? age : -1.;
    }
    int registration_age_band(int row) const {
        const auto age=registrations[row].modeled_return_age;
        return age>=0 ? waitlist_age_band(age) : candidate(row).age_band;
    }
    bool has_documented_non_a1(int row) const {
        return !non_a1_state.empty() && non_a1_state[row]>=0;
    }
    bool non_a1_eligible(int row,const Candidate& c) const {
        return has_documented_non_a1(row) ? non_a1_state[row]>0 : c.consent[0];
    }
    bool documented_non_a1_ineligible(int row,const Candidate& c,const Donor& d) const {
        return c.abo==4 && non_a1_subtype(d.abo) && has_documented_non_a1(row) && !non_a1_state[row];
    }
    int donor_id(int run) const {
        int source=allocations[run].source_donor;
        return source>=0 ? source : run;
    }
    const Donor& donor(int run) const {
        return (amended_donors.empty() ? schedule.donor_profiles : amended_donors)[donor_id(run)];
    }
    const std::uint8_t* antigen_flags(int run) const {
        const int supplied=allocations[run].typing_profile;
        if (supplied>=0) return data.antigen_row(supplied);
        const auto& arrival=schedule.arrivals[donor_id(run)];
        return data.antigen_row(arrival.typing_profile>=0 ? arrival.typing_profile : arrival.profile);
    }
    std::uint8_t kidney_rank_antigens(int run,const std::uint8_t* flags,int listing,int profile) const {
        const auto original=data.antigen_at(flags,profile);
        if (!schedule.kidney_rank_typing || allocations[run].typing_profile>=0 || registrations[listing].replaced_profile>=0)
            return original;
        return schedule.kidney_rank_typing->apply(donor_id(run),listing,original);
    }
    int sides(int run) const {
        const int released=allocations[run].released_sides;
        if (released) return released;
        int supplied=schedule.arrivals[donor_id(run)].sides;
        return supplied ? supplied : donor(run).sides;
    }
    int person(int row) const { return schedule.listings[row].person; }
    bool has_kidney_safety_net(int listing,const Candidate& c) const {
        const auto& registration=registrations[listing];
        if (registration.modeled_return_origin>=0) return false;
        if (registration.transferred_safety_net) return true;
        if (!simulated_liver_priority.empty() && simulated_liver_priority[listing]>=0)
            return simulated_liver_priority[listing] ||
                (!nonliver_safety_net.empty() && nonliver_safety_net[listing]>0);
        return !safety_net.empty() && safety_net[listing]>=0 ? safety_net[listing]>0 : c.prior_liver;
    }

    bool prior_living_donor(int listing,const Candidate& candidate) const {
        if (registrations[listing].replaced_profile>=0) return candidate.prior;
        const int origin=registrations[listing].modeled_return_origin;
        return schedule.listings[origin<0 ? listing : origin].prior_living_donor.value_or(candidate.prior);
    }
    const ReportedCPRA* reported_cpra(int listing) const {
        const auto& state=registrations[listing];
        if (state.updated_cpra) return &*state.updated_cpra;
        const int origin=state.modeled_return_origin;
        const auto& reported=schedule.listings[origin<0 ? listing : origin].reported_cpra;
        return reported && state.replaced_profile<0 ? &*reported : nullptr;
    }
    double kidney_cpra(int listing,const Candidate& candidate) const {
        const auto* reported=reported_cpra(listing);
        return reported ? reported->value : candidate.cpra;
    }
    const Offer& offer(int run, int index) const { return allocations[run].ranks[index]; }
    bool available(int row) const { return registrations[row].active && !people[person(row)].busy(); }
    bool kidney_eligible(int row,CompanionOrgan route) const {
        const auto& registration=registrations[row];
        if (!registration.combined_only) return registration.active;
        return registration.listed && route!=CompanionOrgan::none && route!=CompanionOrgan::pancreas &&
            !(focal_paused && is_focal(row));
    }
    bool is_focal(int row) const { return person(row)==focal_person; }
    static int num(const Allocation& a, Slot slot) {
        return static_cast<int>(std::count(a.slots.begin(),a.slots.end(),slot));
    }
    static bool paired_offer(const Allocation& a,const Offer& offer) {
        return a.en_bloc || offer.dual;
    }
    static int held_side(const Allocation& a,int position) {
        return a.holds[0]==position ? 0 : a.holds[1]==position ? 1 : -1;
    }
    static bool both_open(const Allocation& a) {
        return a.slots[0]==Slot::open && a.slots[1]==Slot::open;
    }
    static int open_offer_units(const Allocation& a) {
        return a.en_bloc ? (a.slots[0]==Slot::open) : num(a,Slot::open);
    }
    static int primary_side(const Allocation& a,int position) {
        for (int side=0;side<2;++side) {
            if (a.primary[side].position==position) return side;
        }
        return -1;
    }
    static PrimaryOffer* find_primary(Allocation& run,int position) {
        if (int side=primary_side(run,position);side>=0) return &run.primary[side];
        if (run.ranked_batch) {
            auto it=run.ranked_batch->reviews.find(position);
            if (it!=run.ranked_batch->reviews.end() && it->second.position>=0) return &it->second;
        }
        return nullptr;
    }
    static int pending_primaries(const Allocation& a) {
        return (a.primary[0].position>=0)+(a.primary[1].position>=0);
    }
    static bool free_for_primary(const Allocation& a,int side) {
        if (a.slots[side]!=Slot::open || a.primary[side].position>=0) return false;
        return side==0 || !(a.en_bloc || (a.primary[0].position>=0 && a.ranks[a.primary[0].position].dual));
    }
    static bool free_for_recipient(const Allocation& a,const Offer& row,int side) {
        return !(row.refused_sides&(1<<side)) && free_for_primary(a,side);
    }
    int pending_donor_primaries(int run) const {
        const auto& original=allocations[donor_id(run)];
        int pending=pending_primaries(original);
        for (int released:original.distinct_released_matches())
            if (released>=0) pending+=pending_primaries(allocations[released]);
        return pending;
    }
    bool primary_capacity(int run) const {
        const auto& a=allocations[run];
        if (!free_for_primary(a,0) && !free_for_primary(a,1)) return false;
        return !allocations[donor_id(run)].ranked_batch && pending_donor_primaries(run)<policy.max_concurrent_primary_offers;
    }
    bool person_has_primary_on_run(const Allocation& a,int recipient) const {
        for (const auto& primary:a.primary) {
            if (primary.position>=0 && person(a.ranks[primary.position].listing)==recipient) return true;
        }
        return false;
    }
    bool person_has_primary(int run,int listing) const {
        int recipient=person(listing);
        const auto& original=allocations[donor_id(run)];
        if (person_has_primary_on_run(original,recipient)) return true;
        for (int released:original.distinct_released_matches())
            if (released>=0 && person_has_primary_on_run(allocations[released],recipient)) return true;
        return false;
    }
    void advance_donor(int run) {
        int original=donor_id(run);
        add(now,Kind::advance,run);
        if (run!=original && !allocations[original].finished) add(now,Kind::advance,original);
        for (int released:allocations[original].distinct_released_matches())
            if (released>=0 && released!=run && !allocations[released].finished)
                add(now,Kind::advance,released);
    }
    static bool can_reach_primary(Status status) {
        return status==Status::awaiting || status==Status::provisional || status==Status::not_sent;
    }
    std::uint64_t key(int run, int row, int purpose) const {
        return mix(schedule.seed ^ mix(run+1) ^ mix((row+1)*std::uint64_t{967}) ^ mix(purpose));
    }
    std::uint64_t allocation_key(int run,int row,int purpose) const {
        const auto& a=allocations[run];
        auto base=key(donor_id(run),row,purpose);
        if (a.source_donor<0) return base;
        if (a.released_sides==3) return mix(base ^ mix(static_cast<std::uint64_t>(a.edition)) ^ mix(356));
        return mix(base ^ mix(2*static_cast<std::uint64_t>(a.edition)+(a.released_sides==2)));
    }
    std::uint64_t offer_key(int run,const Offer& offer,int purpose) const {
        auto base=allocation_key(run,offer.listing,purpose);
        return offer.dual ? mix(base^mix(355)) : base;
    }
    bool program_minimum_bypass(int run,int center) const {
        if (schedule.national_minimum_bypass.empty()) return false;
        const auto& d=donor(run);
        const double probability=schedule.national_minimum_bypass[center][2*kdpi_group(d.kdpi)+d.dcd];
        return probability>0 && draw(key(donor_id(run),center,225))<probability;
    }
    void apply_national_minimum(int run,Offer& offer,double cpra,bool program_bypassed) {
        // The cPRA exemption in 5.1.A includes the reported 99% tier as
        // well as the 100% and zero-mismatch direct routes in 8.6.B.
        if (program_bypassed && offer.route==OfferRoute::national_assistance && cpra<.985) {
            ++allocations[run].national_minimum_bypasses;
            stage(allocations[run],offer,Status::no);
            log(run,offer,"national_minimum_acceptance_bypass");
        }
    }
    static KidneyScoreAge age_at_kidney_match(const Candidate& c,const Listing& row,Time waited,Time at,double modeled_age=-1) {
        if (row.score_birthdays) {
            const auto& ages=*row.score_birthdays;
            if (at<ages[0]) return KidneyScoreAge::under_11;
            if (at<ages[1]) return KidneyScoreAge::age_11_to_17;
            return KidneyScoreAge::adult;
        }
        const double age=modeled_age>=0 ? modeled_age : c.age;
        return age<18 ? kidney_score_age(age+static_cast<double>(waited)/(365.2425*day)) : KidneyScoreAge::adult;
    }

    static double kidney_registration_age_for_classification(const Candidate& c, const Listing& row) {
        if (!row.score_birthdays) return c.age;
        // The kidney tables use only the under-18 boundary for age at registration.
        return row.listed<(*row.score_birthdays)[1] ? 17. : 18.;
    }

    unsigned char offer_filter_exclusions_at_match(double cpra,bool zero,bool urgent,bool minor) const {
        if (schedule.offer_filter_rates.empty() && schedule.documented_offer_filters.empty()) return 0;
        // 5.3.H lists these as the default exclusions for model-identified filters.
        return (cpra>.90 ? filter_high_cpra : 0) | (zero ? filter_zero_abdr : 0) |
            (urgent ? filter_urgent : 0) | (minor ? filter_minor : 0);
    }
    const char* offer_filter_bypass_reason(int run,const Offer& offer,bool evaluate_documented=true) const {
        if (schedule.offer_filter_rates.empty() && schedule.documented_offer_filters.empty()) return nullptr;
        const auto& d=donor(run);
        if (d.marks[4]) return nullptr;
        const auto& c=candidate(offer.listing);
        const bool documented=!schedule.documented_offer_filters.empty() && schedule.documented_offer_filters[c.center];
        if (documented) {
            if (!evaluate_documented) return nullptr;
            const double distance=nautical_miles(d.allocation_origin(),c.location);
            const Time clamp=schedule.arrivals[donor_id(run)].clamp;
            const auto& rules=*schedule.documented_offer_filters[c.center];
            const bool filtered=std::any_of(rules.begin(),rules.end(),[&](const auto& rule) {
                return rule.applies(d,distance,now,clamp,offer.filter_exclusions);
            });
            return filtered ? "documented_kidney_offer_filter_bypass" : nullptr;
        }
        if (schedule.offer_filter_rates.empty()) return nullptr;
        const std::size_t cell=8*kdpi_group(d.kdpi)+4*d.dcd+2*(offer.route!=OfferRoute::local)+
            (offer.filter_exclusions!=0);
        const double p=schedule.offer_filter_rates[c.center][cell];
        // Match data record bypasses under both standard and modified filters.
        if (p==0 || draw(key(donor_id(run),c.center,226))>=p) return nullptr;
        return "kidney_offer_filter_bypass";
    }
    bool bypass_offer_filter(int run,Offer& offer,bool evaluate_documented=true) {
        const char* reason=offer_filter_bypass_reason(run,offer,evaluate_documented);
        if (!reason) return false;
        ++allocations[run].offer_filter_bypasses;
        stage(allocations[run],offer,Status::no);
        log(run,offer,reason);
        return true;
    }
    Time duration(double per_day, std::uint64_t random) const {
        if (per_day<=0.) return schedule.horizon+1;
        double seconds=-std::log1p(-draw(random))*day/per_day;
        return static_cast<Time>(std::clamp(seconds,1.,static_cast<double>(schedule.horizon+1)));
    }
    static double odds(double p,double multiplier) {
        return p*multiplier/(1-p+p*multiplier);
    }

    template<class Visit>
    bool visit_death_duration(Time start,Time end,const std::array<double,3>& base,std::optional<Time> since,
                              const std::optional<ActivityDurationRates>& factors,Visit& visit) const {
        if (!factors || !since) return visit(start,end-start,base);
        auto rates=base;
        for (std::size_t band=0;band<factors->size() && start<end;++band) {
            const Time stop=band<activity_duration_edges.size()
                ? std::min(end,*since+activity_duration_edges[band]) : end;
            if (stop<=start) continue;
            rates[0]=base[0]*(*factors)[band];
            if (!visit(start,stop-start,rates)) return false;
            start=stop;
        }
        return true;
    }

    template<class Visit>
    void exit_rate_spans(const ActivityExitClock& clock,bool active,Time start,Time end,Visit visit) const {
        if (clock.has_medical_inactivity() && !active) {
            visit_death_duration(start,end,(*schedule.medical_exit_rates)[clock.age_band].while_medically_inactive,
                                 clock.medical_since,schedule.medical_death_duration_factors,visit);
            return;
        }
        if (!schedule.tenure_exit_rates) {
            visit(start,end-start,(*schedule.activity_exit_rates)[clock.age_band][active]);
            return;
        }
        const auto& spans=(*schedule.tenure_exit_rates)[clock.age_band][active];
        for (std::size_t span=0;span<spans.size() && start<end;++span) {
            Time stop=span<exit_tenure_edges.size() ? std::min(end,clock.first_listed+exit_tenure_edges[span]) : end;
            if (stop<=start) continue;
            if (active || !schedule.inactive_death_duration_factors) {
                if (!visit(start,stop-start,spans[span])) return;
            } else if (!visit_death_duration(start,stop,spans[span],clock.inactive_since,
                                             schedule.inactive_death_duration_factors,visit)) return;
            start=stop;
        }
    }

    void schedule_activity_exit(int index) {
        auto& clock=exit_clocks[index];
        ++clock.version;
        clock.next_cause=Exit::waiting;
        auto demand=clock.demand;
        exit_rate_spans(clock,clock.active_registrations>0,now,schedule.horizon+1,
                        [&](Time start,Time width,const auto& rates) {
            double earliest=static_cast<double>(width);
            for (int k=0;k<3;++k) {
                if (rates[k]<=0) continue;
                double lag=demand[k]*day/rates[k];
                if (lag<earliest) {
                    earliest=lag;
                    clock.next_cause=static_cast<Exit>(k+1);
                }
            }
            if (clock.next_cause!=Exit::waiting) {
                add(std::max(now+1,start+static_cast<Time>(earliest)),Kind::exit_person,index,clock.version);
                return false;
            }
            double days=static_cast<double>(width)/day;
            for (int k=0;k<3;++k) demand[k]=std::max(0.,demand[k]-rates[k]*days);
            return true;
        });
    }

    void accrue_exit_exposure(ActivityExitClock& clock,bool was_active) {
        exit_rate_spans(clock,was_active,clock.updated,now,[&](Time,Time width,const auto& rates) {
            double days=static_cast<double>(width)/day;
            for (int k=0;k<3;++k) clock.demand[k]=std::max(0.,clock.demand[k]-rates[k]*days);
            return true;
        });
        clock.updated=now;
    }

    void update_exit_activity(int index,bool active_now) {
        auto& clock=exit_clocks[index];
        bool was_active=clock.active_registrations>0;
        clock.active_registrations+=active_now ? 1 : -1;
        if (was_active==(clock.active_registrations>0) || !people[index].started || people[index].exit!=Exit::waiting)
            return;
        accrue_exit_exposure(clock,was_active);
        if (schedule.inactive_death_duration_factors) {
            if (clock.active_registrations>0) clock.inactive_since.reset();
            else clock.inactive_since=now;
        }
        update_medical_exit_spell(clock,!was_active && clock.has_medical_inactivity());
        schedule_activity_exit(index);
    }

    void update_medical_exit_spell(ActivityExitClock& clock,bool was_medical) {
        if (!schedule.medical_death_duration_factors) return;
        if (!clock.in_medical_exit_state()) clock.medical_since.reset();
        else if (!was_medical) clock.medical_since=now;
    }

    void update_medical_inactivity(int index,bool medical) {
        auto& clock=exit_clocks[index];
        const bool was_medical=clock.in_medical_exit_state();
        accrue_exit_exposure(clock,clock.active_registrations>0);
        clock.medically_inactive=medical;
        update_medical_exit_spell(clock,was_medical);
        schedule_activity_exit(index);
    }

    void set_inactivity_reason(int listing,std::optional<bool> medical,const char* event) {
        auto& registration=registrations[listing];
        const bool was_medical=registration.inactivity_reason.value_or(false);
        registration.inactivity_reason=medical;
        const bool is_medical=medical.value_or(false);
        if (was_medical==is_medical) return;
        const int owner=person(listing);
        auto& clock=exit_clocks[owner];
        const bool change_exit_rate=people[owner].started && clock.active_registrations==0 && !clock.medically_inactive &&
            clock.medical_registrations==static_cast<int>(was_medical) && people[owner].exit==Exit::waiting;
        if (change_exit_rate) accrue_exit_exposure(clock,false);
        clock.medical_registrations+=is_medical ? 1 : -1;
        if (change_exit_rate) {
            update_medical_exit_spell(clock,was_medical);
            schedule_activity_exit(owner);
        }
        out.medical_activity << policy.name << ',' << owner << ',' << listing << ',' << now << ',' << event << '\n';
    }

    void set_opening_exit_spell_durations(int owner) {
        if (now!=0 || (!schedule.medical_death_duration_factors && !schedule.inactive_death_duration_factors)) return;
        auto& clock=exit_clocks[owner];
        if (clock.active_registrations>0) return;
        const bool medical=schedule.medical_death_duration_factors && clock.in_medical_exit_state() && !clock.medically_inactive;
        if (!medical && !schedule.inactive_death_duration_factors) return;
        // Opening histories describe the current registrations. Joint inactivity
        // is documented from the latest start of those ongoing inactive spells.
        std::optional<Time> since;
        for (int row:people[owner].registrations) {
            const auto activity_since=registrations[row].activity_since;
            if (!activity_since) {
                since.reset();
                break;
            }
            since=std::max(since.value_or(*activity_since),*activity_since);
        }
        const bool change_medical=medical && clock.medical_since!=since;
        const bool change_inactive=schedule.inactive_death_duration_factors && clock.inactive_since!=since;
        if (change_medical) clock.medical_since=since;
        if (change_inactive) clock.inactive_since=since;
        if (change_medical || change_inactive) schedule_activity_exit(owner);
    }

    void enter_linked_heart(int heart) {
        const auto& entry=schedule.heart_registrations[heart];
        const bool allowed=registrations[entry.kidney_listing].listed;
        if (allowed) pending_heart_entries.erase(heart);
        out.linked_heart_entries << policy.name << ',' << now << ",kidney_first," << entry.kidney_listing << ',' << allowed << '\n';
    }

    void register_patient(int index,const KidneyReturn* returning=nullptr) {
        int owner=person(index);
        auto& p=people[owner];
        const auto& entry = schedule.listings[index];
        const Time listed_at=registrations[index].listed_at;
        if (auto found=schedule.kidney_entries_after_heart.find(index);found!=schedule.kidney_entries_after_heart.end()) {
            const auto& heart=schedule.heart_registrations[found->second];
            const bool allowed=p.exit==Exit::waiting && !heart_recipients_assigned.contains(heart.recipient);
            out.linked_heart_entries << policy.name << ',' << now << ",heart_first," << index << ',' << allowed << '\n';
            if (!allowed) return;
        }
        if (schedule.planned_registrations.contains(index))
            out.planned_registrations << policy.name << ',' << now << ',' << entry.person << ',' << entry.profile << ','
                                      << entry.active_override << ',' << (p.exit==Exit::waiting) << '\n';
        if (p.exit!=Exit::waiting) return;
        const auto& c=candidate(index);
        auto& r=registrations[index];
        p.registrations.push_back(index);
        r.listed=true;
        r.credit_start=returning ? zero_waiting_credit : entry.credit_start;
        r.urgent_certified=returning && returning->sampled_epts ? false : c.urgent;
        if (listed_at<0 && c.urgent_days>0)
            r.urgency_accrued=static_cast<Time>(std::llround(std::min(c.urgent_days,120.*366)*day));
        if (!schedule.opening_urgency.empty()) {
            auto recorded=schedule.opening_urgency.find(index);
            if (recorded!=schedule.opening_urgency.end()) {
                r.urgent_certified=recorded->second.certified;
                r.urgency_accrued=recorded->second.accrued;
            }
        }
        r.combined_only=!returning && entry.combined_only;
        r.active_without_pause=r.combined_only ? false : returning ? returning->active!=0
                                        : entry.active_override<0 ? c.starts_active : entry.active_override!=0;
        set_active(index,r.active_without_pause && !(focal_paused && owner==focal_person));
        r.activity_since=entry.activity_since;
        if (listed_at>=0 && !r.activity_since) r.activity_since=now;
        r.ever_active=entry.ever_active || r.active_without_pause;
        if (!returning && entry.opening_medical_inactivity)
            set_inactivity_reason(index,entry.opening_medical_inactivity,"opening_medical_inactivity");
        ++listed;
        if (!schedule.conditional_kidney_listings.empty() && schedule.conditional_kidney_listings.contains(index)) {
            const bool enters_market=!p.started && std::ranges::all_of(followup_listings_by_person[owner],
                [&](int row){ return schedule.conditional_kidney_listings.contains(row); });
            trace_liver_followup(index,enters_market ? "kidney_registered_new_person" : "kidney_registered");
        }
        if (!p.started) {
            p.started=true;
            ++waiting_people;
            if (returning) ++returning_people;
            else if (now==0) ++initial_people;
            else ++new_people;
            if (!returning && now>0 && !entrant_progress.empty())
                entrant_progress[owner]=entrant_progress_bit(EntrantProgress::registered) |
                    (r.active ? entrant_progress_bit(EntrantProgress::initially_active) : 0);
            const int age_band=registration_age_band(index);
            if (exit_clocks.empty()) {
                const auto& rates=schedule.waitlist_rates[age_band].exits;
                Time first=schedule.horizon+1;
                int cause=0;
                for (int k=0;k<3;++k) {
                    Time wait=duration(rates[k],key(owner,p.kidney_reentries,k+30));
                    if (wait<first) { first=wait; cause=k+1; }
                }
                add(now+first,Kind::exit_person,owner,5*p.kidney_reentries+cause);
            } else {
                auto& clock=exit_clocks[owner];
                clock.opened=clock.updated=now;
                clock.first_listed=listed_at;
                clock.age_band=age_band;
                if (schedule.inactive_death_duration_factors && clock.active_registrations==0) clock.inactive_since=now;
                for (int k=0;k<3;++k) clock.demand[k]=-std::log1p(-draw(key(owner,p.kidney_reentries,k+30)));
                schedule_activity_exit(owner);
            }
        } else if (!exit_clocks.empty()) {
            auto& clock=exit_clocks[owner];
            // All opening registrations arrive together on the event clock.
            // Use the oldest recorded opening listing for the age band.
            if (now==clock.opened && listed_at<clock.first_listed) {
                clock.first_listed=listed_at;
                clock.age_band=c.age_band;
                schedule_activity_exit(owner);
            }
        }
        set_opening_exit_spell_durations(owner);
        schedule_status(index);
        if (!closure_clocks.empty()) {
            auto& clock=closure_clocks[index];
            clock.updated=now;
            clock.remaining=-std::log1p(-draw(key(index,0,211)));
            for (int row:p.registrations) update_closure_clock(row);
        }
        if (is_focal(index)) save_focal_status();
    }

    bool update_waiting_credit(int row,Time credit) {
        auto& listing=registrations[row];
        if (!listing.listed || people[person(row)].exit!=Exit::waiting) return false;
        stop_urgency(listing);
        listing.credit_start=credit;
        start_urgency(row);
        if (!urgency_versions.empty()) schedule_generated_urgency(row);
        return true;
    }

    void schedule_kidney_return(int prior) {
        const auto found=schedule.kidney_returns.find(prior);
        if (found==schedule.kidney_returns.end()) return;
        const auto& plan=found->second;
        const auto& registration=registrations[prior];
        Time credit=registration.credit_start;
        if (credit==prepared_waiting_credit) credit=registration.listed_at-candidate(prior).qual_prior;
        kidney_return_history.emplace(prior,KidneyReturnHistory{now,credit});
        add(now+plan.relist_after,Kind::kidney_return,prior);
        if (plan.qualify_after>=0 &&
            (plan.reinstate_after<0 || plan.qualify_after<plan.reinstate_after || credit==zero_waiting_credit))
            add(now+std::max(plan.relist_after,plan.qualify_after),Kind::qualify_returning_kidney_registration,prior);
        if (plan.reinstate_after>=0)
            add(now+plan.reinstate_after,Kind::reinstate_kidney_waiting_credit,prior);
    }

    void trace_kidney_return(int prior,const KidneyReturn& plan,const char* event,Time credit=zero_waiting_credit,int epts=-1) {
        out.kidney_returns << policy.name << ',' << now << ',' << person(prior) << ',' << prior << ','
                           << plan.listing << ',' << event << ',';
        if (credit!=zero_waiting_credit) out.kidney_returns << credit;
        out.kidney_returns << ',';
        if (epts>=0) out.kidney_returns << epts;
        out.kidney_returns << ',' << (plan.sampled_epts ? "registry_model" : "supplied_case") << '\n';
    }

    void return_to_kidney_waitlist(int prior) {
        const auto& plan=schedule.kidney_returns.at(prior);
        auto& p=people[person(prior)];
        if (p.exit!=Exit::deceased_tx || p.exit_at!=kidney_return_history.at(prior).transplant) return;
        p.exit=Exit::waiting;
        p.exit_at=-1;
        p.started=false;
        p.registrations.clear();
        ++p.kidney_reentries;
        auto& next=registrations[plan.listing];
        next.listed_at=now;
        if (plan.sampled_epts) {
            const auto& previous=registrations[prior];
            const auto& birth=schedule.listings[prior].score_birthdays;
            double age=registration_age(prior,candidate(prior))+static_cast<double>(now-previous.listed_at)/(365.2425*day);
            if (birth) age=18+static_cast<double>(now-(*birth)[1])/(365.2425*day);
            next.modeled_return_age=static_cast<float>(age);
            next.modeled_return_origin=previous.modeled_return_origin>=0 ? previous.modeled_return_origin : prior;
            next.replaced_profile=previous.replaced_profile;
            next.updated_cpra=previous.updated_cpra;
            next.return_epts=*plan.sampled_epts;
        }
        register_patient(plan.listing,&plan);
        trace_kidney_return(prior,plan,"returned",zero_waiting_credit,next.return_epts);
    }

    void update_return_credit(int prior,bool reinstate) {
        const auto& plan=schedule.kidney_returns.at(prior);
        const auto history=kidney_return_history.at(prior);
        auto& registration=registrations[plan.listing];
        const Time credit=reinstate ? (history.prior_credit==zero_waiting_credit ? registration.credit_start : history.prior_credit)
                                   : history.transplant+plan.qualify_after;
        if (!update_waiting_credit(plan.listing,credit)) return;
        const int epts=reinstate ? plan.reinstated_epts : -1;
        if (reinstate) registration.return_epts=epts;
        trace_kidney_return(prior,plan,reinstate ? "waiting_credit_reinstated" : "new_waiting_credit_started",credit,epts);
    }

    void apply_waiting_credit(int index) {
        const auto& update=schedule.waiting_credit_updates[index];
        const bool applied=update_waiting_credit(update.listing,update.credit_start);
        out.credit_updates << policy.name << ',' << schedule.listings[update.listing].profile << ',' << now << ',';
        if (update.credit_start!=zero_waiting_credit) out.credit_updates << update.credit_start;
        out.credit_updates << ',' << applied << '\n';
    }

    Time ranked_credit_start(int row) const {
        const auto& state=registrations[row];
        return state.credit_start==prepared_waiting_credit ? state.listed_at-candidate(row).qual_prior : state.credit_start;
    }

    void apply_waiting_time_transfer(const WaitingTimeTransfer& transfer) {
        const int earlier=transfer.earlier, next=transfer.destination;
        const bool earlier_open=earlier>=0 && registrations[earlier].listed;
        const auto closed=transfer_source_removals.find(earlier);
        const bool applied=registrations[next].listed && (earlier_open ||
            (!transfer.exchange && (earlier<0 || closed!=transfer_source_removals.end())));
        Time earlier_after=zero_waiting_credit, next_after=zero_waiting_credit;
        if (applied) {
            const Time next_before=ranked_credit_start(next);
            Time carried=zero_waiting_credit;
            if (earlier_open) {
                carried=ranked_credit_start(earlier);
            } else {
                const Time removed=earlier<0 ? transfer.earlier_removed : closed->second;
                const Time start=earlier<0 ? (transfer.earlier_credited_days<0 ? zero_waiting_credit
                    : removed-transfer.earlier_credited_days*day) : ranked_credit_start(earlier);
                if (start!=zero_waiting_credit)
                    carried=std::max(removed,registrations[next].listed_at)-std::max<Time>(0,removed-start);
            }
            if (transfer.exchange) {
                earlier_after=next_before;
                update_waiting_credit(earlier,earlier_after);
                next_after=carried;
            } else {
                next_after=carried==zero_waiting_credit ? next_before : next_before==zero_waiting_credit
                    ? carried : std::min(carried,next_before);
            }
            update_waiting_credit(next,next_after);
            if (transfer.include_safety_net) registrations[next].transferred_safety_net=true;
            if (earlier_open && !transfer.exchange) close_registration(earlier);
        }
        out.waiting_transfers << policy.name << ',' << transfer.earlier_profile << ',' << schedule.listings[next].profile
                              << ',' << now << ',' << applied << ',' << (applied && earlier_open && !transfer.exchange) << ',';
        if (earlier_after!=zero_waiting_credit) out.waiting_transfers << earlier_after;
        out.waiting_transfers << ',';
        if (next_after!=zero_waiting_credit) out.waiting_transfers << next_after;
        out.waiting_transfers << ',' << (applied && transfer.include_safety_net) << '\n';
    }

    void record_dialysis_start(int index) {
        const auto& patient=people[index];
        // Daily EPTS priority uses the same precomputed onset date. Only listed patients can be ranked.
        bool still_listed=patient.exit==Exit::waiting &&
            std::any_of(patient.registrations.begin(),patient.registrations.end(),[&](int row){
                return registrations[row].listed;
            });
        out.dialysis_starts << policy.name << ',' << index << ',' << now << ',' << still_listed << '\n';
    }

    void save_candidate_profile_update(const CandidateProfileUpdate& update,bool applied,int closed,int released) {
        out.profile_updates << policy.name << ',' << schedule.listings[update.listing].profile << ','
                            << update.replacement << ',' << now << ',' << applied << ',' << closed << ',' << released << '\n';
    }

    void apply_candidate_profile(int index) {
        const auto& update=schedule.candidate_profile_updates[index];
        auto& registration=registrations[update.listing];
        if (!registration.listed) {
            save_candidate_profile_update(update,false,0,0);
            return;
        }
        stop_urgency(registration);
        registration.replaced_profile=update.replacement;
        registration.updated_cpra.reset();
        registration.return_epts=-1;
        candidate_profiles_changed=true;
        registration.urgent_certified=candidate(update.listing).urgent;
        start_urgency(update.listing);
        if (!urgency_versions.empty()) schedule_generated_urgency(update.listing);
        add(now,Kind::refresh_candidate_eligibility,index);
    }

    void apply_candidate_cpra(int index) {
        const auto& update=schedule.candidate_cpra_updates[index];
        auto& registration=registrations[update.listing];
        const bool applied=registration.listed && people[person(update.listing)].exit==Exit::waiting;
        if (applied) registration.updated_cpra=reported_score(candidate(update.listing),update.value);
        out.cpra_updates << policy.name << ',' << schedule.listings[update.listing].profile << ','
                         << now << ',' << update.value << ',' << applied << '\n';
    }

    void refresh_candidate_eligibility(int index) {
        const auto& update=schedule.candidate_profile_updates[index];
        const auto& c=candidate(update.listing);
        const auto& listing=schedule.listings[update.listing];
        const auto& state=registrations[update.listing];
        const bool minor=age_at_kidney_match(c,listing,now-state.listed_at,now,state.modeled_return_age)!=KidneyScoreAge::adult;
        int closed=0,released=0;
        const int existing=static_cast<int>(allocations.size());
        for (int run=0;run<existing;++run) {
            auto& a=allocations[run];
            if (a.finished || a.ranks.empty()) continue;
            const auto flags=data.antigen_at(antigen_flags(run),update.replacement);
            const auto& d=donor(run);
            const bool compatible=!(flags&17) && data.abo[d.abo][c.abo][static_cast<bool>(flags&2)]!='X';
            const bool blood_eligible=c.abo!=4 || !non_a1_subtype(d.abo) || non_a1_eligible(update.listing,c);
            const bool eligible=compatible && blood_eligible && !screened(c,d,flags,minor,a.en_bloc && !a.split_released_kidneys);
            if (!a.combined_acceptances && eligible &&
                (c.accepts_both_kidneys || !a.dual_entries || a.split_released_kidneys)) continue;
            for (int position=0;position<static_cast<int>(a.ranks.size());++position) {
                const auto& offer=a.ranks[position];
                if (offer.listing!=update.listing) continue;
                if (offer.combined!=CompanionOrgan::none) {
                    if (combined_compatible(offer.combined,d,c,flags,kidney_cpra(update.listing,c))) continue;
                } else if (eligible && (!offer.dual || c.accepts_both_kidneys)) continue;
                auto change=close_ineligible_entry(run,position,"candidate_profile_ineligible");
                closed+=change==EligibilityClosure::entry;
                released+=change==EligibilityClosure::hold;
            }
        }
        save_candidate_profile_update(update,true,closed,released);
    }

    void change_non_a1_eligibility(int listing,bool eligible) {
        non_a1_state[listing]=eligible;
        if (eligible) return;
        // Preserve the published rank order. A lapse closes an existing
        // offer, and a renewal is used on subsequent match lists.
        const int existing=static_cast<int>(allocations.size());
        for (int run=0;run<existing;++run) {
            const auto& a=allocations[run];
            if (a.finished || a.ranks.empty() || !non_a1_subtype(donor(run).abo)) continue;
            for (int position=0;position<static_cast<int>(a.ranks.size());++position) {
                const auto& offer=a.ranks[position];
                if (offer.listing==listing && offer.combined==CompanionOrgan::none)
                    close_ineligible_entry(run,position,"non_a1_eligibility_ended");
            }
        }
    }

    EligibilityClosure close_ineligible_entry(int run,int position,const char* reason) {
        auto& a=allocations[run];
        auto& offer=a.ranks[position];
        if (offer.status==Status::hold) {
            int side=held_side(a,position);
            log(run,offer,reason);
            release_held(run,side,HoldRelease::final_checks);
            return EligibilityClosure::hold;
        }
        if (auto* review=find_primary(a,position)) {
            decline(run,position,*review,PrimaryOutcome::candidate_unavailable,reason);
            return EligibilityClosure::entry;
        }
        if (can_reach_primary(offer.status)) {
            stage(a,offer,Status::no);
            log(run,offer,reason);
            add(now,Kind::advance,run);
            return EligibilityClosure::entry;
        }
        return EligibilityClosure::none;
    }

    void schedule_status(int i) {
        if (!documented_activity_until.empty() && now<documented_activity_until[i]) return;
        auto& r=registrations[i];
        if (r.combined_only) return;
        bool first_activation=!r.ever_active && !r.active_without_pause && r.listed_at>0;
        int age=registration_age_band(i);
        auto random=key(i,r.switches++,60);
        Time wait;
        if (schedule.timed_activity_rates && r.activity_since) {
            auto kind=r.active_without_pause ? ActivityChange::inactivation : r.ever_active ? ActivityChange::reactivation :
                ActivityChange::first_activation;
            const auto& rates=kind==ActivityChange::reactivation && r.inactivity_reason
                ? (*schedule.medical_activity_rates)[age].reactivation[*r.inactivity_reason]
                : (*schedule.timed_activity_rates)[age][static_cast<int>(kind)];
            Time elapsed=now-std::max(*r.activity_since,now-activity_duration_edges.back());
            wait=timed_activity_wait(rates,elapsed,random);
        } else {
            const auto& rates=schedule.waitlist_rates[age];
            double rate=first_activation ? rates.first_activation : r.active_without_pause ? rates.inactivation : rates.reactivation;
            wait=duration(rate,random);
        }
        add(now+wait,Kind::change_status,i);
    }

    Time timed_activity_wait(const ActivityDurationRates& rates,Time elapsed,std::uint64_t random) const {
        double demand=-std::log1p(-draw(random));
        Time until=0;
        for (std::size_t group=0;group<rates.size();++group) {
            Time width=group<activity_duration_edges.size()
                ? std::max<Time>(0,activity_duration_edges[group]-elapsed) : schedule.horizon+1;
            width=std::min(width,schedule.horizon-now+1-until);
            double rate=rates[group]/day;
            if (width<=0) continue;
            double hazard=rate*width;
            if (rate>0 && demand<hazard)
                return std::max<Time>(1,until+static_cast<Time>(demand/rate));
            demand-=hazard;
            until+=width;
            elapsed+=width;
        }
        return schedule.horizon+1;
    }
    void change_status(int i) {
        auto& r=registrations[i];
        if (!r.listed) return;
        const bool activating=!r.active_without_pause;
        change_registration_activity(i,activating);
        if (!activating && schedule.medical_activity_rates) {
            const auto share=(*schedule.medical_activity_rates)[registration_age_band(i)].inactivation_share;
            set_inactivity_reason(i,draw(key(i,r.switches,4213))<share,"entered_medical_inactivity");
        }
        if (!urgency_versions.empty() && eligible_for_generated_urgency(i) &&
            urgency_qualification(i)<=now &&
            draw(key(i,urgency_versions[i],4212))<schedule.generated_medical_urgency->on_reactivation)
            certify_generated_urgency(i,"at_reactivation");
        schedule_status(i);
    }

    std::pair<int,bool> change_registration_activity(int i,int status) {
        auto& r=registrations[i];
        if (r.active_without_pause==(status==1) && r.combined_only==(status==2)) return {0,false};
        r.active_without_pause=status==1;
        r.combined_only=status==2;
        bool previous=r.active;
        set_active(i,r.active_without_pause && !(focal_paused && is_focal(i)));
        if (r.inactivity_reason)
            set_inactivity_reason(i,std::nullopt,status==1 ? "returned_to_active" : "registration_status_changed");
        r.activity_since=now;
        r.ever_active=r.ever_active || r.active_without_pause;
        if (r.active!=previous) {
            if (r.active) ++activations; else ++inactivations;
        }
        if (!closure_clocks.empty()) update_closure_clock(i);
        int closed=0;
        bool released=false;
        if (previous && !r.active) {
            closed=close_unavailable_primaries(i,"registration_inactive");
        }
        if (!r.active) released=release_registration_hold(i,HoldRelease::candidate_inactive);
        if (is_focal(i)) save_focal_status();
        return {closed,released};
    }

    void apply_documented_activity(const RegistrationActivity& event) {
        const auto& state=registrations[event.listing];
        const bool applied=state.listed;
        auto [closed,released]=std::pair{0,false};
        if (applied) {
            if (event.active<0) schedule_status(event.listing);
            else std::tie(closed,released)=change_registration_activity(event.listing,event.active);
        }
        out.registration_activity << policy.name << ',' << schedule.listings[event.listing].profile << ',' << now << ','
                                  << event.active << ',' << applied << ',' << closed << ',' << released << '\n';
    }

    void set_focal_inactivity(bool paused) {
        auto& patient=people[focal_person];
        if (patient.exit!=Exit::waiting) return;
        if (focal_rule->medical_inactivity && !paused) update_medical_inactivity(focal_person,false);
        focal_paused=paused;
        for (int i:patient.registrations) {
            auto& r=registrations[i];
            if (!r.listed) continue;
            bool available=r.active_without_pause && !paused;
            if (available==r.active) continue;
            set_active(i,available);
            if (available) ++activations; else ++inactivations;
            if (!closure_clocks.empty()) update_closure_clock(i);
            if (!available) close_unavailable_primaries(i,"registration_inactive");
        }
        if (focal_rule->medical_inactivity && paused) update_medical_inactivity(focal_person,true);
        if (paused && patient.busy()) release_held(patient.hold_run,patient.hold_side,HoldRelease::candidate_inactive);
        save_focal_status();
    }

    void update_closure_clock(int index) {
        auto& clock=closure_clocks[index];
        const auto& registration=registrations[index];
        int center=candidate(index).center;
        const auto& rows=people[person(index)].registrations;
        bool at_risk=registration.listed && std::any_of(rows.begin(),rows.end(),[&](int other){
            return registrations[other].listed && candidate(other).center!=center;
        });
        double rate=at_risk ? (*schedule.registration_closure_rates)[registration.active] : 0.;
        if (rate==clock.rate) return;
        clock.remaining=std::max(0.,clock.remaining-clock.rate*static_cast<double>(now-clock.updated)/day);
        clock.updated=now;
        clock.rate=rate;
        ++clock.version;
        if (rate==0.) return;
        double seconds=clock.remaining/rate*day;
        if (seconds<=schedule.horizon-now)
            add(now+std::max<Time>(1,static_cast<Time>(std::ceil(seconds))),Kind::close_registration,index,clock.version);
    }

    void close_registration(int index) {
        auto& registration=registrations[index];
        if (!registration.listed) return;
        auto& patient=people[person(index)];
        if (!schedule.waiting_time_transfers.empty()) transfer_source_removals.emplace(index,now);
        registration.listed=false;
        set_active(index,false);
        if (registration.inactivity_reason)
            set_inactivity_reason(index,std::nullopt,"registration_closed");
        --listed;
        ++registration_closures;
        if (!closure_clocks.empty())
            for (int row:patient.registrations) update_closure_clock(row);
        if (is_focal(index) && focal_rule) {
            out.focal_closures << policy.name << ',' << now << ',' << schedule.listings[index].profile << ','
                               << candidate(index).center << '\n';
            save_focal_status();
        }
        close_unavailable_primaries(index,"registration_closed");
        release_registration_hold(index,HoldRelease::registration_closed);
    }

    void stop_urgency(RegistrationState& state) {
        if (state.urgency_since>=0) {
            state.urgency_accrued+=std::max<Time>(0,now-state.urgency_since);
            state.urgency_since=-1;
        }
    }

    void start_urgency(int listing) {
        auto& state=registrations[listing];
        if (!state.active || !state.urgent_certified || state.credit_start==zero_waiting_credit) return;
        state.urgency_since=std::max(now,urgency_qualification(listing));
    }

    Time urgency_qualification(int listing) const {
        const auto& state=registrations[listing];
        return state.credit_start==prepared_waiting_credit
            ? state.listed_at-candidate(listing).qual_prior : state.credit_start;
    }

    bool eligible_for_generated_urgency(int listing) const {
        const auto& state=registrations[listing];
        return state.listed && state.active && !state.urgent_certified &&
            state.credit_start!=zero_waiting_credit && !(focal_rule && is_focal(listing));
    }

    void schedule_generated_urgency(int listing) {
        const int version=++urgency_versions[listing];
        if (!eligible_for_generated_urgency(listing)) return;
        const Time from=std::max(now,urgency_qualification(listing));
        if (from>=schedule.horizon) return;
        const auto wait=duration(schedule.generated_medical_urgency->per_active_day,key(listing,version,4211));
        if (wait<=schedule.horizon-from) add(from+wait,Kind::generated_urgency,listing,version);
    }

    void certify_generated_urgency(int listing,const char* cause) {
        if (!eligible_for_generated_urgency(listing) || urgency_qualification(listing)>now) return;
        ++urgency_versions[listing];
        registrations[listing].urgent_certified=true;
        start_urgency(listing);
        out.urgency_events << policy.name << ',' << listing << ',' << now << ',' << cause << '\n';
    }

    void set_active(int listing,bool value) {
        auto& state=registrations[listing];
        if (state.active==value) return;
        auto& group=active_by_blood[candidate(listing).abo];
        state.active=value;
        if (value) {
            start_urgency(listing);
            state.active_position=static_cast<int>(group.size());
            group.push_back(listing);
            ++active;
        } else {
            stop_urgency(state);
            int last=group.back();
            group[state.active_position]=last;
            registrations[last].active_position=state.active_position;
            group.pop_back();
            state.active_position=-1;
            --active;
        }
        if (!urgency_versions.empty()) schedule_generated_urgency(listing);
        if (!exit_clocks.empty()) update_exit_activity(person(listing),value);
    }
    void exit_person(int index, Exit why) {
        auto& p=people[index];
        if (p.exit!=Exit::waiting || !p.started) return;
        if (why==Exit::other && schedule.medical_exit_rates) {
            const auto& clock=exit_clocks[index];
            const int state=clock.active_registrations>0 ? 1 : clock.has_medical_inactivity() ? 2 : 0;
            const double share=(*schedule.medical_exit_rates)[clock.age_band].medical_removal_share[state];
            if (draw(key(index,p.kidney_reentries,4192))<share) why=Exit::too_sick;
        }
        p.exit=why;
        p.exit_at=now;
        --waiting_people;
        ++exits[static_cast<int>(why)];
        for (int i : p.registrations) {
            listed-=registrations[i].listed;
            set_active(i,false);
            registrations[i].listed=false;
            if (registrations[i].inactivity_reason)
                set_inactivity_reason(i,std::nullopt,"left_waitlist");
            close_unavailable_primaries(i,"patient_unavailable");
        }
        if (index==focal_person) save_focal_status();
        if (p.busy()) release_held(p.hold_run,p.hold_side,HoldRelease::recipient_exit);
    }

    void save_focal_status() {
        if (!focal_rule) return;
        const auto& p=people[focal_person];
        bool is_active=std::any_of(p.registrations.begin(),p.registrations.end(),[&](int row){
            return registrations[row].active;
        });
        out.focal_status << policy.name << ',' << now << ',' << is_active << ',' << static_cast<int>(p.exit)
                         << ',' << p.busy() << '\n';
    }

    void save_forecast_offer(int index,const Allocation& a,int side,const Offer& o,Time deadline=-1) {
        if (!focal_rule || !is_focal(o.listing)) return;
        const auto& d=donor(index);
        out.forecast_offers << policy.name << ',' << now << ',' << donor_id(index) << ',' << (paired_offer(a,o) ? 2 : side) << ','
                            << o.listing << ',' << candidate(o.listing).center << ',' << o.rank << ','
                            << d.kdpi << ',' << d.dcd << ',' << d.age_months << ',' << o.distance << ','
                            << (deadline>=0 ? deadline : o.combined==CompanionOrgan::none ? a.primary[side].deadline : a.combined_deadline)
                            << ',' << allocation_route(o.combined) << '\n';
    }

    struct QueuedNotice { int run, position, order; };
    struct QueuedPrimary { int run, position; Time age; };

    void restore_market() {
        std::map<int,std::vector<QueuedNotice>> queues;
        std::vector<QueuedPrimary> queued_primaries;
        for (auto [center,remaining]:schedule.occupied_teams) {
            ++programs[center].teams;
            add(remaining,Kind::team_available,center);
        }
        for (int run=0;run<schedule.restored_count();++run) {
            const auto& start=schedule.restored(run);
            restore_allocation(run,start,queues,queued_primaries);
            if (!start.other_match) continue;
            int side=start.other_match->local_sides()==1 ? 0 : 1;
            int other=static_cast<int>(allocations.size());
            auto& match=allocations.emplace_back();
            match.source_donor=run;
            match.released_sides=1<<side;
            match.edition=1;
            allocations[run].slots[side]=Slot::moved_to_new_match;
            allocations[run].released_runs[side]=other;
            restore_allocation(other,*start.other_match,queues,queued_primaries);
        }

        if (schedule.forecast.has_offer()) {
            int row=schedule.forecast.focal_listing;
            if (consent_ineligible(candidate(row),donor(0)))
                throw std::runtime_error("The supplied current offer conflicts with the starting candidate's required consent");
            if (documented_non_a1_ineligible(row,candidate(row),donor(0)))
                throw std::runtime_error("The supplied current offer requires documented non-A1 eligibility");
        }
        const int starting_matches=static_cast<int>(allocations.size());
        for (int run=0;run<starting_matches;++run) {
            auto& a=allocations[run];
            if (!a.restored) continue;
            const auto& d=donor(run);
            if (d.kdpi<=85 && !d.marks[4] && !a.en_bloc && !a.dual_entries &&
                (non_a1_state.empty() || !non_a1_subtype(d.abo))) continue;
            for (int position=0;position<static_cast<int>(a.ranks.size());++position) {
                const auto& offer=a.ranks[position];
                const auto& c=candidate(offer.listing);
                if (consent_ineligible(c,d) || documented_non_a1_ineligible(offer.listing,c,d) ||
                    (paired_offer(a,offer) && !c.accepts_both_kidneys))
                    close_ineligible_entry(run,position,"required_consent_unmet");
            }
        }

        if (schedule.forecast.has_offer()) {
            auto& index=allocations.front();
            ++index.patients;
            ++index.actionable_offers;
            index.first_actionable_at=first_call=now;
            first_call_donor=0;
            first_kdpi=donor(0).kdpi;
            int side=schedule.forecast.primary_slot();
            first_call_side=schedule.forecast.side;
            int position=index.primary[side].position;
            const auto& offer=index.ranks[position];
            log(0,offer,"actionable_patient_offer");
            save_forecast_offer(0,index,side,offer);
            patient_reply(0,position,true);
        }

        // Seed every opening queue after restoring the already occupied teams.
        // Stable order settles equal opening times across restored matches.
        std::stable_sort(queued_primaries.begin(),queued_primaries.end(),
            [](const auto& a,const auto& b){ return a.age>b.age; });
        for (const auto& job:queued_primaries) {
            const int center=candidate(allocations[job.run].ranks[job.position].listing).center;
            auto& queue=primary_programs[center].queue;
            if (queue.empty()) add(now,Kind::primary_dispatch,center);
            queue.push_back({job.run,job.position});
        }
        for (auto& [center,notices]:queues) {
            bool crosses_runs=notices.front().run!=notices.back().run;
            bool explicit_order=std::any_of(notices.begin(),notices.end(),[](const auto& notice){ return notice.order>=0; });
            if (crosses_runs || explicit_order) {
                std::sort(notices.begin(),notices.end(),[](const auto& a,const auto& b){ return a.order<b.order; });
                if (notices.front().order<0 || std::adjacent_find(notices.begin(),notices.end(),
                    [](const auto& a,const auto& b){ return a.order==b.order; })!=notices.end())
                    throw std::runtime_error("Outstanding notices need a distinct queue order within each center");
            }
            for (const auto& notice:notices) programs[center].queue.emplace_back(notice.run,notice.position);
            dispatch_program_work(center);
        }
        if (schedule.forecast.has_offer() && schedule.forecast.next_notification<0 && schedule.outreach_continuation.empty())
            reschedule(0,now+policy.cadence);
    }

    void restore_allocation(int run,const RestoredAllocation& supplied,std::map<int,std::vector<QueuedNotice>>& queues,
                            std::vector<QueuedPrimary>& queued_primaries) {
        auto& a=allocations[run];
        a.restored=true;
        int original=donor_id(run);
        const auto& d=donor(run);
        a.en_bloc=supplied.en_bloc;
        if (a.en_bloc && d.weight_kg>=18)
            throw std::runtime_error("The starting en bloc match conflicts with the donor's weight");
        a.donor_interest_odds=run==original ? schedule.donor_interest.draw_odds(donor(run),key(run,0,92)) :
            allocations[original].donor_interest_odds;
        a.donor_program_odds=run==original ? schedule.donor_program_proceed.draw_odds(d,key(run,0,93)) :
            allocations[original].donor_program_odds;
        a.opened_at=supplied.match_started.value_or(schedule.arrivals[original].arrival);
        if (supplied.release_hospital_profile>=0) {
            if (static_cast<std::size_t>(supplied.release_hospital_profile)>=data.candidates.size())
                throw std::runtime_error("Unknown starting released match hospital profile");
            a.ranking_origin=data.candidates[supplied.release_hospital_profile].location;
        }
        a.ready=supplied.ready;
        a.expiry=supplied.allocation_end;
        const auto clamp=schedule.arrivals[original].clamp;
        if (supplied.placed_sides && clamp>now)
            throw std::runtime_error("A previously transplanted kidney requires cross-clamp at or before opening");
        for (int side=0;side<2;++side) {
            if (supplied.open_sides & (1<<side)) a.slots[side]=Slot::open;
            if (supplied.placed_sides & (1<<side)) a.slots[side]=Slot::placed;
            if (supplied.expired_sides & (1<<side)) a.slots[side]=Slot::expired;
            a.primary_tried[side]=(supplied.primary_tried & (1<<side))!=0;
            const auto& at=supplied.open_kidney_locations[side];
            if (at.profile>=0) {
                if (!schedule.post_acceptance_clock.active() || at.available<clamp ||
                    static_cast<std::size_t>(at.profile)>=data.candidates.size())
                    throw std::runtime_error("Starting open kidney location needs a known hospital, recovery, and staged clock");
                kidney_handoffs[original][side]={at.available,at.profile};
            }
        }
        a.cursor=supplied.ranks.size();
        const int donor_profile=schedule.arrivals[original].profile;
        const auto* flags=data.antigen_row(donor_profile);
        const double ranking_kdpi=a.en_bloc ? 20 : d.kdpi;
        for (const auto& row:supplied.ranks) {
            if (schedule.pancreas_only(row.listing))
                throw std::runtime_error("A starting kidney-alone match cannot include a kidney-pancreas-only registration");
            int j=static_cast<int>(a.ranks.size());
            if (row.dual && (sides(original)!=3 || d.kdpi<35 || (d.weight_kg>0 && d.weight_kg<18)))
                throw std::runtime_error("The starting dual ranking conflicts with the donor");
            const auto& c=candidate(row.listing);
            const double cpra=kidney_cpra(row.listing,c);
            const bool zero=data.antigen_at(flags,current_profile(row.listing))&2;
            const auto& registration=registrations[row.listing];
            const bool urgent=registration.urgency_since>=0 && registration.urgency_since<=now;
            const bool minor_at_match=age_at_kidney_match(c,schedule.listings[row.listing],
                a.opened_at-registration.listed_at,a.opened_at)!=KidneyScoreAge::adult;
            int allocation_class=row.allocation_class;
            if (!allocation_class) {
                const char matched=data.abo[d.abo][c.abo][zero];
                const bool prior_liver=has_kidney_safety_net(row.listing,c);
                allocation_class=kidney_tier({ranking_kdpi,row.distance,cpra,
                    kidney_registration_age_for_classification(c,schedule.listings[row.listing]),
                    c.epts,zero,prior_living_donor(row.listing,c),urgent,prior_liver,
                    matched=='I' ? "I" : matched=='P' ? "P" : "X",blood[d.abo],blood[c.abo],
                    row.dual ? "both" : "one",minor_at_match}).number;
            }
            const bool priority_cpra=allocation_class>=1 && allocation_class<=4;
            const auto route=kidney_offer_route(nautical_miles(d.allocation_origin(),c.location)>250,zero,priority_cpra);
            const bool opo_selects_side=opo_selects_kidney_side(zero,allocation_class,ranking_kdpi);
            const auto exclusions=offer_filter_exclusions_at_match(
                cpra,zero,urgent && registration.urgency_since<=a.opened_at,minor_at_match);
            a.ranks.push_back({row.listing,row.distance,j+1,row.dual,route,opo_selects_side,exclusions});
            auto& o=a.ranks.back();
            a.dual_entries+=row.dual;
            a.rank_hash=mix(a.rank_hash ^ mix(row.listing+1) ^ (row.dual ? mix(355) : 0));
            auto status=static_cast<IndexStatus>(row.status);
            if (paired_offer(a,o) && (j==supplied.primary_position || status==IndexStatus::held) &&
                !candidate(row.listing).accepts_both_kidneys)
                throw std::runtime_error("A starting paired primary or hold requires documented willingness");
            if (j==supplied.primary_position) {
                set_primary(a,supplied.primary_slot(),j,supplied.decision_deadline);
                if (!supplied.other_primary) a.front=j;
                stage(a,o,Status::primary);
            } else if (j==supplied.other_primary_position) {
                auto& other=*supplied.other_primary;
                set_primary(a,other.side,j,other.deadline);
                stage(a,o,Status::primary);
            } else if (status==IndexStatus::provisional) {
                stage(a,o,Status::provisional);
            } else if (status==IndexStatus::closed) {
                stage(a,o,Status::no);
            } else if (status==IndexStatus::awaiting_review) {
                stage(a,o,Status::awaiting);
            } else if (status==IndexStatus::held) {
                stage(a,o,Status::hold);
            } else {
                apply_national_minimum(run,o,cpra,program_minimum_bypass(run,c.center));
                if (o.status==Status::not_sent) a.cursor=std::min(a.cursor,static_cast<std::size_t>(j));
            }
        }
        a.list_size=static_cast<int>(a.ranks.size());
        a.primaries=pending_primaries(a);
        if (a.primaries>0) {
            a.first_primary_at=now;
        }
        for (int side=0;side<2;++side) {
            const auto& hold=supplied.holds[side];
            if (hold.listing<0) continue;
            for (int held=0;held<2;++held) {
                if (!(hold.sides&(1<<held))) continue;
                a.slots[held]=Slot::held;
                a.primary_tried[held]=true;
            }
            a.holds[side]=hold.position;
            a.restored_pair_hold=hold.sides==3;
            remember_hold(run,side,hold.listing);
            if (hold.transport) {
                const auto& trip=*hold.transport;
                if (!schedule.post_acceptance_clock.active() || trip.departure<clamp || trip.accepted<a.opened_at)
                    throw std::runtime_error("Starting held kidney transport needs recovery and a staged clock");
                a.accepted_at[side]=trip.accepted;
                a.accepted_clocks[side]={trip.departure,trip.check_in,hold.final_check,current_profile(hold.listing),
                                         trip.final_check_passes,hold.final_check<now && trip.final_check_passes==1};
                if (hold.sides==3) a.accepted_clocks[1]=a.accepted_clocks[0];
                if (hold.final_check>=now) add(hold.final_check,Kind::post_acceptance_check,run,hold.position);
                add(trip.reperfusion,Kind::crossmatch_done,run,hold.position);
            } else {
                add(hold.final_check,Kind::crossmatch_done,run,hold.position);
            }
        }
        add(a.expiry,Kind::expire,run);
        if (supplied.next_notification>=0) reschedule(run,supplied.next_notification,WaveTiming::restored);
        if (!schedule.is_index(run) && supplied.side>=0)
            resume_primary(run,supplied.primary_slot(),supplied.phase,supplied.primary_elapsed,queued_primaries);
        if (supplied.other_primary) {
            const auto& other=*supplied.other_primary;
            resume_primary(run,other.side,other.phase,other.elapsed,queued_primaries);
        }
        if (!schedule.is_index(run)) add(a.ready,Kind::ready,run);
        for (const auto& pending:supplied.contacts) {
            int center=candidate(a.ranks[pending.positions.front()].listing).center;
            int position=static_cast<int>(a.contacts.size());
            Time notice_age=pending.notice_age;
            if (notice_age<0 && pending.deadline<supplied.allocation_end) notice_age=hour-pending.deadline;
            if (notice_age<0 && (schedule.initial_reply_clock.active() ||
                                (schedule.program_ranges.active() && pending.positions.size()>1)))
                throw std::runtime_error("The reply model needs the age of a starting notice capped by allocation stop");
            Contact contact{center,pending.deadline,{},now-std::max<Time>(0,notice_age)};
            for (int ranked_position:pending.positions) {
                if (candidate(a.ranks[ranked_position].listing).center!=center)
                    throw std::runtime_error("A starting notice spans more than one transplant center");
                contact.rows.push_back(ranked_position);
            }
            if (schedule.program_ranges.active()) std::sort(contact.rows.begin(),contact.rows.end());
            a.contacts.push_back(std::move(contact));
            add(pending.deadline,Kind::initial_deadline,run,position);
            if (pending.elapsed_review<0) {
                queues[center].push_back({run,position,pending.queue_order});
            } else {
                if (pending.team_remaining>0) {
                    ++programs[center].teams;
                    add(pending.team_remaining,Kind::team_available,center);
                }
                resume_initial_review(run,position,pending.elapsed_review);
            }
        }
    }

    void resume_primary(int run,int side,int phase,Time elapsed,std::vector<QueuedPrimary>& queued_primaries) {
        auto& a=allocations[run];
        auto& primary=a.primary[side];
        if (static_cast<PrimaryPhase>(phase)==PrimaryPhase::queued_program_review) {
            primary.queued_at=now;
            queued_primaries.push_back({run,primary.position,elapsed});
            add(primary.deadline,Kind::primary_deadline,run,primary.position);
            return;
        }
        bool patient=static_cast<PrimaryPhase>(phase)==PrimaryPhase::patient_reply;
        primary.patient_reached=patient;
        if (patient) ++a.patients;
        else {
            primary.queued_at=primary.program_started_at=now;
            primary.program_trace_center=candidate(a.ranks[primary.position].listing).center;
            if (!primary_programs.empty()) occupy_primary_team(run,side);
        }
        auto delay=primary_lag(run,a.ranks[primary.position],patient,elapsed);
        if (delay && *delay<=primary.deadline)
            add(*delay,patient ? Kind::patient_reply : Kind::primary_reply,run,primary.position);
        add(primary.deadline,Kind::primary_deadline,run,primary.position);
    }

    std::optional<Time> primary_lag(int run,Offer& offer,bool patient,Time elapsed=-1) {
        auto stage=patient ? DecisionStage::patient : DecisionStage::program;
        int center=candidate(offer.listing).center;
        if (schedule.clinical.applies(stage,center)) {
            auto outcome=schedule.clinical.decide(stage,center,donor(run),elapsed,patient ? 1 : policy.primary_odds,
                offer_key(run,offer,patient ? 179 : 178));
            if (!outcome) return std::nullopt;
            (patient ? offer.patient_decision : offer.program_decision)=outcome->second;
            return outcome->first;
        }
        if (patient && focal_rule && is_focal(offer.listing) &&
            focal_rule->later_choice==static_cast<int>(LaterChoice::modeled))
            throw std::runtime_error("Modeled focal replies require linked patient responses at the listing center");
        Time support=2*static_cast<Time>(patient ? policy.patient_review : policy.primary_review)-std::max<Time>(0,elapsed);
        if (support<=0) return std::nullopt;
        int purpose=elapsed<0 ? (patient ? 106 : 104) : (patient ? 175 : 174);
        return 1+static_cast<Time>(draw(offer_key(run,offer,purpose))*support);
    }

    const ReplyDelays& initial_delays(const Contact& contact,int rank) const {
        const auto& clock=schedule.initial_reply_clock;
        return clock.active() ? clock.at(rank,contact.center,contact.noticed_at) : data.reply;
    }

    Time initial_response_time(const Contact& contact,int rank,bool interest,std::uint64_t random) const {
        Time origin=schedule.initial_reply_clock.active() ? contact.noticed_at : now;
        return std::max(now,origin+initial_delays(contact,rank)[mix(random)%samples][interest]);
    }

    const ProgramRanges::Group& range_group(int run,const Contact& contact,int size) const {
        return schedule.program_ranges.group(contact.noticed_at-allocations[run].opened_at,size);
    }

    double range_chance(const ProgramRanges::Group& group) const {
        return std::min(1.,group.probability*policy.program_range_scale);
    }

    using ResponseSamples=std::array<std::vector<int>,2>;

    bool resume_fitted_range(int run,int position,const std::vector<ResponseSamples>& replies,
                             const std::vector<double>& survival,Time elapsed) {
        auto& a=allocations[run];
        auto& c=a.contacts[position];
        const auto& group=range_group(run,c,static_cast<int>(c.rows.size()));
        double chance=range_chance(group);
        std::array<std::vector<int>,samples> patterns;
        std::array<double,samples+1> log_weights;
        log_weights.fill(-std::numeric_limits<double>::infinity());
        double log_individual=0;
        int impossible=0;
        std::vector<double> log_survival;
        for (double value:survival) {
            double term=value>0 ? std::log(value) : 0;
            log_survival.push_back(term);
            log_individual+=term;
            impossible+=value==0;
        }
        if (!impossible) log_weights[0]=std::log1p(-chance)+log_individual;
        if (chance>0) {
            for (int i=0;i<samples;++i) {
                auto& mask=patterns[i];
                mask=group.patterns[i].positions(static_cast<int>(c.rows.size()));
                double remainder=log_individual;
                int unresolved_zero=impossible;
                for (int row:mask) {
                    remainder-=log_survival[row];
                    unresolved_zero-=survival[row]==0;
                }
                double range_survival=static_cast<double>(replies[mask.front()][0].size())/samples;
                if (!unresolved_zero && range_survival>0)
                    log_weights[i+1]=std::log(chance/samples)+std::log(range_survival)+remainder;
            }
        }
        double maximum=*std::max_element(log_weights.begin(),log_weights.end());
        if (!std::isfinite(maximum)) return false;
        for (double& weight:log_weights) weight=std::exp(weight-maximum);
        auto random=allocation_key(run,a.ranks[c.rows.front()].listing,189);
        double amount=draw(random)*std::accumulate(log_weights.begin(),log_weights.end(),0.);
        double running=0;
        std::size_t choice=0;
        for (std::size_t i=0;i<log_weights.size();++i) {
            if (log_weights[i]==0) continue;
            choice=i;
            running+=log_weights[i];
            if (amount<running) break;
        }
        if (choice) {
            const auto& mask=patterns[choice-1];
            for (int i:mask) c.range_rows.push_back(c.rows[i]);
            const auto& delays=replies[mask.front()][0];
            Time response=now+delays[mix(random+1)%delays.size()]-elapsed;
            if (response<=c.deadline) add(response,Kind::range_reply,run,position);
        }
        return true;
    }

    void resume_initial_review(int run,int position,Time elapsed_review) {
        auto& a=allocations[run];
        auto& c=a.contacts[position];
        Time elapsed=schedule.initial_reply_clock.active() ? now-c.noticed_at : elapsed_review;
        auto surviving = [&](int rank) {
            std::array<std::vector<int>,2> delays;
            for (const auto& pair:initial_delays(c,rank)) {
                for (int kind=0;kind<2;++kind)
                    if (pair[kind]>elapsed) delays[kind].push_back(pair[kind]);
            }
            return delays;
        };
        std::vector<ResponseSamples> by_listing;
        by_listing.reserve(c.rows.size());
        bool fitted=schedule.program_ranges.active() && c.rows.size()>1;
        double base_range=!fitted && c.rows.size()>1 ? std::min(1.,data.range_rate*policy.program_range_scale) : 0;
        auto center=schedule.center_interest_odds.find(c.center);
        double multiplier=a.donor_interest_odds*(center==schedule.center_interest_odds.end() ? 1 : center->second);
        std::vector<double> posterior;
        std::vector<double> survival_by_listing;
        double log_individual=std::log1p(-base_range);
        for (int j:c.rows) {
            const auto& o=a.ranks[j];
            const auto& delays=by_listing.emplace_back(surviving(o.rank));
            double no_survival=static_cast<double>(delays[0].size())/samples;
            double yes_survival=static_cast<double>(delays[1].size())/samples;
            double yes=odds(data.probability(donor(run),o.rank,o.distance).provisional,multiplier);
            double survival=yes*yes_survival+(1-yes)*no_survival;
            log_individual+=std::log(survival);
            posterior.push_back(survival>0 ? yes*yes_survival/survival : 0);
            if (fitted) survival_by_listing.push_back(survival);
        }
        if (fitted) {
            if (!resume_fitted_range(run,position,by_listing,survival_by_listing,elapsed)) return;
        } else {
            const auto& range_delays=by_listing.front()[0];
            double log_range=std::log(base_range*static_cast<double>(range_delays.size())/samples);
            double normalizer=std::max(log_range,log_individual);
            if (!std::isfinite(normalizer)) return;
            double individual_mass=std::exp(log_individual-normalizer);
            double range_mass=std::exp(log_range-normalizer);
            auto random=allocation_key(run,a.ranks[c.rows.front()].listing,170);
            if (draw(random)<range_mass/(range_mass+individual_mass)) {
                Time response=now+range_delays[mix(random+1)%range_delays.size()]-elapsed;
                if (response<=c.deadline) add(response,Kind::range_reply,run,position);
                return;
            }
        }
        for (std::size_t i=0;i<c.rows.size();++i) {
            int j=c.rows[i];
            if (std::binary_search(c.range_rows.begin(),c.range_rows.end(),j)) continue;
            auto& o=a.ranks[j];
            auto choice=offer_key(run,o,171);
            o.interest=draw(choice)<posterior[i];
            const auto& delays=by_listing[i][o.interest];
            if (delays.empty()) continue;
            Time response=now+delays[mix(choice+1)%delays.size()]-elapsed;
            if (response<=c.deadline) add(response,Kind::initial_reply,run,j);
        }
    }

    void apply_biopsy_report(const PairedBiopsyReport& report) {
        auto& run=allocations[report.donor];
        run.kidney_scar_difference=report.scar_difference;
        const int before=run.difficult_sides;
        const bool one_difficult=before==1 || before==2;
        const bool early=!run.finished && now<run.expiry && both_open(run) &&
            !run.primary_tried[0] && !run.primary_tried[1];
        // The report informs an existing draw of exactly one difficult side.
        // After either side reaches primary, preserve the history of that draw.
        const bool used=one_difficult && early && !run.en_bloc && !run.combined_blocks_kidney && !run.recovery_damage_sides;
        if (used)
            run.difficult_sides=draw(key(report.donor,0,91))<report.left_difficulty_probability ? 1 : 2;
        out.paired_biopsies << policy.name << ',' << report.donor << ',' << now << ',' << used << ',' << early
                            << ',' << before << ',' << run.difficult_sides << ',' << report.left_difficulty_probability << '\n';
    }

    void open_run(int index) {
        auto& run=allocations[index];
        const auto& arrival=schedule.arrivals[index];
        const auto& d=donor(index);
        run.opened_at=now;
        run.donor_interest_odds=schedule.donor_interest.draw_odds(d,key(index,0,92));
        run.donor_program_odds=schedule.donor_program_proceed.draw_odds(d,key(index,0,93));
        run.ready=std::max(now,arrival.information_ready.value_or(arrival.clamp-policy.info_lead));
        run.expiry=std::min(now+policy.max_elapsed,arrival.clamp+policy.max_cold);
        if (policy.kidney_rescue!=KidneyRescuePolicy::native) {
            if (d.age_months<18*12) throw std::runtime_error("Paper rescue requires adult donors");
            run.ready=std::max(now,arrival.clamp);
            if (!schedule.rescue_calibration) run.expiry=std::numeric_limits<Time>::max();
            else run.expiry=std::min(run.expiry,run.ready+schedule.rescue_calibration->sample(
                d.kdpi,key(index,0,325)).cold);
        }
        int recovered=sides(index);
        const double weight=schedule.kidney_donor_weight(index);
        run.en_bloc=recovered==3 && weight>0 && weight<18;
        for (int side=0;side<2;++side) if (recovered&(1<<side)) run.slots[side]=Slot::open;
        // This shared draw changes willingness on a side at every program.
        // It leaves placement possible for either side under any policy.
        const auto& difficulty_table=data.kidney_difficulty(policy.use_prepared_donor_difficulty,arrival.companion_recovery);
        const auto& difficulty=difficulty_table[recovered==3][kdpi_group(d.kdpi)][d.dcd];
        const auto [one_difficult,two_difficult]=arrival.kidney_difficulty.value_or(std::array{difficulty[0],difficulty[1]});
        double u=draw(key(index,0,90));
        if (u<two_difficult) run.difficult_sides=recovered;
        else if (!run.en_bloc && u<two_difficult+one_difficult)
            run.difficult_sides=recovered==3 ? (draw(key(index,0,91))<.5 ? 1:2) : recovered;
        if (run.expiry<=now) {
            log_focal_arrival(index,false,true);
            expire(index);
            return;
        }
        auto plan=schedule.combined_offers.find(index);
        if (plan!=schedule.combined_offers.end() || generates_pancreas_match(index) || generates_heart_match(index) ||
            generates_lung_match(index) || generates_liver_match(index)) {
            run.combined_blocks_kidney=true;
            if (plan!=schedule.combined_offers.end()) run.combined_candidates=&plan->second;
            if (schedule.trace_focal_arrivals)
                out.events << policy.name << ',' << now << ',' << index << ",donor_open_combined_priority,-1,0," << d.kdpi << '\n';
            add(std::min(run.ready,run.expiry),Kind::combined_open,index);
        } else {
            schedule_recovery_damage(index,recovered);
            open_kidney_only_match(index,false);
        }
    }

    void schedule_recovery_damage(int index,int recovered) {
        auto& run=allocations[index];
        if (!schedule.recovery_damage || recovered!=3 || schedule.kidney_donor_weight(index)<18 || !run.difficult_sides) return;
        const auto& d=donor(index);
        const int count=run.difficult_sides==3 ? 2 : 1;
        const auto& [one,two]=(*schedule.recovery_damage)[4*kdpi_group(d.kdpi)+2*d.dcd+count-1];
        const double sample=draw(key(index,0,981));
        if (sample<two) run.recovery_damage_sides=3;
        else if (sample<two+one)
            run.recovery_damage_sides=count==1 ? run.difficult_sides : (draw(key(index,0,982))<.5 ? 1 : 2);
        if (run.recovery_damage_sides==0) return;
        run.difficult_sides&=~run.recovery_damage_sides;
        add(std::max(now,schedule.arrivals[index].clamp),Kind::recovery_damage,index);
    }

    void apply_recovery_damage(int original) {
        const int damaged=allocations[original].recovery_damage_sides;
        int withdrawn=0, primary_closed=0, acceptances_cancelled=0;
        for (int side=0;side<2;++side) {
            if (!(damaged&(1<<side))) continue;
            const int released=allocations[original].released_runs[side];
            const int index=released<0 ? original : released;
            auto& run=allocations[index];
            if (run.slots[side]!=Slot::open && run.slots[side]!=Slot::held) continue;
            const bool held_pair=run.holds[0]>=0 && paired_offer(run,run.ranks[run.holds[0]]) && !run.split_released_kidneys;
            const int held=held_pair ? 0 : side;
            if (run.holds[held]>=0) {
                auto& offer=run.ranks[run.holds[held]];
                clear_hold(index,held);
                run.accepted_clocks[held]={};
                if (held_pair) run.accepted_clocks[1]={};
                stage(run,offer,Status::no);
                log(index,offer,"acceptance_cancelled_for_recovery_damage");
                wake_after_hold(person(offer.listing));
                ++acceptances_cancelled;
                ++run.releases;
                if (held_pair) run.slots[1-side]=Slot::open;
            }
            const bool primary_pair=run.primary[0].position>=0 && paired_offer(run,run.ranks[run.primary[0].position]);
            const int review=primary_pair ? 0 : side;
            if (run.primary[review].position>=0) {
                auto& offer=run.ranks[run.primary[review].position];
                const bool called=run.primary[review].patient_reached;
                stage(run,offer,Status::no);
                log(index,offer,"primary_closed_for_recovery_damage");
                clear_primary(index,review,called ? PrimaryOutcome::allocation_ended_after_contact :
                                                    PrimaryOutcome::allocation_ended_before_contact);
                ++primary_closed;
            }
            run.slots[side]=Slot::expired;
            withdrawn|=1<<side;
            if (num(run,Slot::open)+num(run,Slot::held)==0) finish(index);
            else advance_donor(index);
        }
        out.recovery_damage << policy.name << ',' << original << ',' << now << ',' << damaged << ','
                            << withdrawn << ',' << primary_closed << ',' << acceptances_cancelled << '\n';
    }

    void clear_combined_candidates(Allocation& run) {
        run.combined_candidates=nullptr;
        run.live_combined_candidates.reset();
    }

    void apply_positive_donor_result(int event) {
        const auto& result=schedule.positive_donor_results[event];
        auto& d=amended_donors[result.donor];
        const bool hiv=result.mask & (1u<<hiv_donor_marker);
        const auto update=hiv ? MatchUpdate::hiv : MatchUpdate::hepatitis;
        constexpr std::array labels{"hcv_antibody_positive","hcv_nat_positive","hbv_core_antibody_positive",
                                    "hbv_nat_positive","hiv_positive"};
        for (std::size_t marker=0;marker<labels.size();++marker) {
            if (!(result.mask & (1u<<marker))) continue;
            d.marks[marker]=true;
            out.events << policy.name << ',' << now << ',' << result.donor << ',' << labels[marker] << ",-1,0," << d.kdpi << '\n';
        }
        const auto current=allocations[result.donor].distinct_released_matches();
        const std::array matches{result.donor,current[0],current[1]};
        for (int index:matches) {
            if (index<0) continue;
            const auto& prior=allocations[index];
            if (prior.finished) continue;
            if (prior.combined_blocks_kidney || prior.combined_candidates)
                throw std::runtime_error("A positive donor result during multiorgan review needs a multiorgan rerun case");
            for (int position:prior.holds)
                if (position>=0 && prior.ranks[position].combined!=CompanionOrgan::none)
                    throw std::runtime_error("A positive donor result after multiorgan acceptance needs a multiorgan rerun case");
        }
        for (int index:matches) {
            if (index<0) continue;
            auto& prior=allocations[index];
            if (prior.finished) continue;
            close_primary_reviews(index);
            for (auto& offer:prior.ranks) {
                if (offer.status==Status::awaiting || offer.status==Status::provisional || offer.status==Status::primary) {
                    log(index,offer,hiv ? "offer_closed_for_positive_hiv_result" : "offer_closed_for_positive_hepatitis_result");
                    stage(prior,offer,Status::no);
                }
            }
            prior.front=prior.cursor=prior.ranks.size();
            prior.organ_center_pending=false;
            for (int side=0;side<2;++side) {
                if (prior.holds[side]<0) continue;
                if (hiv) {
                    // Reissue the offer with the new result so any acceptance reflects that result.
                    trace_result_for_holder(index,side,"kidney_acceptance_withdrawn_for_positive_hiv_result");
                    release_held(index,side,HoldRelease::positive_hiv_result);
                } else {
                    start_hepatitis_review(index,side,event);
                }
            }
        }
        for (int index:matches) {
            if (index<0) continue;
            auto& prior=allocations[index];
            if (prior.finished) continue;
            const int open=(prior.slots[0]==Slot::open) | (2*(prior.slots[1]==Slot::open));
            if (open && now<prior.expiry) {
                const int next=prepare_result_match(index,open,update);
                start_result_match(next);
            } else if (open) {
                expire(index);
            }
        }
    }

    int prepare_result_match(int index,int sides,MatchUpdate update) {
        const auto& prior=allocations[index];
        const int next=prepare_followup_match(index,donor_id(index),sides);
        auto& match=allocations[next];
        match.match_update=update;
        match.ready=std::max(now,prior.ready);
        rank_run(next,prior.ranking_origin.value_or(donor(index).allocation_origin()),prior.ranking_exclusions.get(),
                 "ranked",false);
        return next;
    }

    void trace_result_for_holder(int index,int side,const char* event) {
        const auto& run=allocations[index];
        const auto& offer=run.ranks[run.holds[side]];
        out.events << policy.name << ',' << now << ',' << donor_id(index) << ',' << event << ','
                   << offer.listing << ',' << offer.rank << ',' << donor(index).kdpi << '\n';
    }

    void trace_release_route(int index,const char* event) {
        out.events << policy.name << ',' << now << ',' << donor_id(index) << ',' << event
                   << ",-1,0," << donor(index).kdpi << '\n';
    }

    void apply_documented_kidney_release(const DocumentedKidneyRelease& release) {
        const bool hla=release.cause==DocumentedReleaseCause::hla;
        const char* cancelled=hla ? "donor_hla_discrepancy_cancelled_acceptance" :
            (release.cause==DocumentedReleaseCause::biopsy ? "kidney_biopsy_cancelled_acceptance" :
             "kidney_organ_specific_test_cancelled_acceptance");
        const char* unmatched=hla ? "donor_hla_discrepancy_no_matching_acceptance" :
            (release.cause==DocumentedReleaseCause::biopsy ? "kidney_biopsy_no_matching_acceptance" :
             "kidney_organ_specific_test_no_matching_acceptance");
        const auto& intended=people[person(release.listing)];
        const int index=intended.hold_run, side=intended.hold_side;
        if (index>=0 && donor_id(index)==release.donor) {
            const auto& run=allocations[index];
            const auto& offer=run.ranks[run.holds[side]];
            const int held=paired_offer(run,offer) && !run.split_released_kidneys ? 3 : 1<<side;
            if (offer.listing==release.listing && held==release.sides) {
                if (offer.combined!=CompanionOrgan::none)
                    throw std::runtime_error("A documented kidney release needs a kidney-alone acceptance");
                documented_refusals[release.donor][person(release.listing)]|=held;
                trace_result_for_holder(index,side,cancelled);
                release_held(index,side,HoldRelease::final_checks,&release);
                return;
            }
        }
        out.events << policy.name << ',' << now << ',' << release.donor << ',' << unmatched << ',' << release.listing
                   << ",0," << donor(release.donor).kdpi << '\n';
    }

    void start_hepatitis_review(int index,int side,int event) {
        const auto& run=allocations[index];
        const auto& offer=run.ranks[run.holds[side]];
        const int sides=paired_offer(run,offer) && !run.split_released_kidneys ? 3 : 1<<side;
        const auto key=std::pair{index,side};
        auto prior=hepatitis_reviews.find(key);
        HepatitisReview review{event,prepare_result_match(index,sides,MatchUpdate::hepatitis),sides};
        if (prior!=hepatitis_reviews.end()) {
            review.check_due=prior->second.check_due;
            review.transplant_due=prior->second.transplant_due;
            finish(prior->second.draft);
        }
        hepatitis_reviews.insert_or_assign(key,review);
        trace_result_for_holder(index,side,"hepatitis_hospital_notified");
        trace_result_for_holder(index,side,"hepatitis_updated_match_prepared");
        const auto& reply=schedule.positive_donor_results[event].replies[sides];
        add(now+(reply ? reply->delay : hepatitis_reply_window),Kind::hepatitis_hospital_reply,index,2*event+side);
    }

    void reply_to_hepatitis_result(int index,int item) {
        const int event=item/2, side=item%2;
        auto review=hepatitis_reviews.find({index,side});
        if (review==hepatitis_reviews.end() || review->second.result!=event) return;
        auto& state=review->second;
        const auto& reply=schedule.positive_donor_results[event].replies[state.sides];
        if (!reply || !reply->accept) {
            trace_result_for_holder(index,side,reply ? "hepatitis_hospital_declined" : "hepatitis_hospital_reply_deadline");
            release_held(index,side,HoldRelease::hepatitis_review);
            return;
        }
        trace_result_for_holder(index,side,"hepatitis_hospital_reconfirmed");
        state.pending=false;
        auto& run=allocations[index];
        const int position=run.holds[side];
        if (state.check_due) {
            run.accepted_clocks[side].final_check=now;
            add(now,Kind::post_acceptance_check,index,position);
            state.check_due=false;
        }
        if (state.transplant_due) {
            add(now,Kind::crossmatch_done,index,position);
            state.transplant_due=false;
        }
    }

    void start_result_match(int next) {
        auto& match=allocations[next];
        const int previous=match.previous_run;
        transfer_sides(next);
        if (num(allocations[previous],Slot::open)+num(allocations[previous],Slot::held)==0) finish(previous);
        match.ready=std::max(now,match.ready);
        const bool hiv=match.match_update==MatchUpdate::hiv;
        const char* event=hiv ? "kidney_match_reexecuted_for_hiv" : "kidney_match_reexecuted_for_hepatitis";
        out.events << policy.name << ',' << now << ',' << donor_id(next) << ',' << event
                   << ",-1,0," << donor(next).kdpi << '\n';
        for (const auto& offer:match.ranks) {
            if (!is_focal(offer.listing)) continue;
            log(next,offer,hiv ? "ranked_after_positive_hiv_result" : "ranked_after_positive_hepatitis_result");
            if (first_call>=0 && now>first_call) ++focal_ranked_after_call;
        }
        start_notices(next);
    }

    void open_kidney_only_match(int index,bool after_combined,bool keep_pancreas_review=false) {
        auto& run=allocations[index];
        run.combined_blocks_kidney=false;
        if (!keep_pancreas_review) clear_combined_candidates(run);
        if (now>=run.expiry) { expire(index); return; }
        if (num(run,Slot::open)==0 && num(run,Slot::held)==0) { finish(index); return; }
        run.opened_at=now;
        run.front=run.cursor=run.ranks.size();
        run.kidney_only_list_started=num(run,Slot::open)>0;
        if (run.joint_release_hospital && run.kidney_only_list_started) {
            const int side=run.released_sides==1 ? 0 : 1;
            const auto& excluded=failed_holders.at({donor_id(index),side});
            run.primary_tried[side]=false;
            rank_run(index,*run.joint_release_hospital,&excluded,"ranked_after_joint_pancreas_release");
            start_notices(index,false);
            return;
        }
        const bool focal_ranked=run.kidney_only_list_started &&
            rank_run(index,donor(index).allocation_origin(),nullptr,after_combined ? "ranked_after_combined" : "ranked");
        if (!after_combined) log_focal_arrival(index,focal_ranked,false);
        start_notices(index);
    }

    bool combined_compatible(CompanionOrgan organ,const Donor& donor,const Candidate& candidate,unsigned char flags,
                             std::optional<double> cpra=std::nullopt) const {
        const bool zero_abdr=flags&2;
        const bool blood_match=organ==CompanionOrgan::pancreas
            ? kidney_pancreas_class(donor,candidate,zero_abdr,0,false,cpra)>0
            : data.abo[donor.abo][candidate.abo][zero_abdr]!='X';
        return !(flags&17) && blood_match && (!donor.marks[4] || (candidate.consent[7] && candidate.consent[8]));
    }

    unsigned char combined_antigens(int index,int profile) const {
        return data.antigen_at(antigen_flags(index),profile);
    }

    bool generates_heart_match(int index) const {
        return !schedule.heart_registrations.empty() &&
            schedule.arrivals[index].companion_recovery>=0 &&
            (schedule.arrivals[index].companion_recovery&companion_recovery_bit(CompanionOrgan::heart));
    }

    bool generates_lung_match(int index) const {
        return !schedule.lung_registrations.empty() && schedule.arrivals[index].lung_sides>0;
    }

    bool generates_liver_match(int index) const {
        const int mask=schedule.arrivals[index].companion_recovery;
        return !schedule.liver_registrations.empty() && mask>=0 &&
            (mask&companion_recovery_bit(CompanionOrgan::liver));
    }

    bool active_companion_recipient(int listing) const {
        if (listing<0) return true;
        const auto& patient=people[person(listing)];
        // Kidney-list exits do not end a separate active companion registration.
        return patient.exit!=Exit::death && !patient.busy();
    }

    const HeartStatusPeriod* active_heart_period(int position) const {
        const auto& entry=schedule.heart_registrations[position];
        if (pending_heart_entries.contains(position) || heart_recipients_assigned.contains(entry.recipient) ||
            !active_companion_recipient(entry.kidney_listing))
            return nullptr;
        return entry.active_period(now);
    }

    const LungStatusPeriod* active_lung_period(int position) const {
        const auto& entry=schedule.lung_registrations[position];
        if (lung_recipients_assigned.contains(entry.recipient) || !active_companion_recipient(entry.kidney_listing))
            return nullptr;
        return entry.active_period(now);
    }

    const LiverStatusPeriod* active_liver_period(int position) const {
        const auto& entry=schedule.liver_registrations[position];
        if (liver_recipients_assigned.contains(entry.recipient) || !active_companion_recipient(entry.kidney_listing))
            return nullptr;
        return entry.active_period(now);
    }

    bool can_offer_companion_kidney(int index,CompanionOrgan organ,int listing,int side) const {
        const auto& run=allocations[index];
        if (!run.combined_blocks_kidney || run.en_bloc || run.slots[side]!=Slot::open || listing<0 ||
            schedule.pancreas_only(listing) || !kidney_eligible(listing,organ) || people[person(listing)].busy()) return false;
        const int profile=current_profile(listing);
        return combined_compatible(organ,donor(index),data.candidates[profile],combined_antigens(index,profile));
    }

    static bool heart_kidney_priority(const HeartStatusPeriod& status,double distance) {
        return distance<=500 && (status.status>=7 || (status.status<=5 && status.renal_eligibility_confirmed));
    }

    bool can_offer_heart_kidney(int index,const HeartRegistration& entry,const HeartStatusPeriod& status,
                                double distance,int side) const {
        return heart_kidney_priority(status,distance) &&
            can_offer_companion_kidney(index,CompanionOrgan::heart,entry.kidney_listing,side);
    }

    static bool liver_kidney_priority(const LiverRegistration& entry,const LiverStatusPeriod& period,
                                      double distance,bool discretionary) {
        return liver_allocation::mandatory_kidney(entry,period,distance) ||
            (discretionary && period.renal_eligibility_confirmed);
    }

    double lung_score(const LungRegistration& entry,const LungStatusPeriod& period,double distance) const {
        return period.non_distance_points+lung_allocation::patient_points(data.candidates[entry.profile].abo,
            entry.pediatric_at_listing,entry.prior_living_donor)+lung_allocation::placement_points(distance);
    }

    std::vector<CombinedOffer>& append_to_combined_match(Allocation& run) {
        if (!run.live_combined_candidates) {
            run.live_combined_candidates=std::make_unique<std::vector<CombinedOffer>>();
            if (run.combined_candidates) *run.live_combined_candidates=*run.combined_candidates;
            run.combined_candidates=run.live_combined_candidates.get();
        }
        return *run.live_combined_candidates;
    }

    void generate_heart_matches(int index) {
        if (!generates_heart_match(index)) return;
        auto& run=allocations[index];
        const auto& recovering=donor(index);
        auto& offers=append_to_combined_match(run);
        std::vector<std::tuple<int,Time,int,int>> ranked;
        const int side=draw(key(index,0,254))<schedule.first_kidney_left[1] ? 0 : 1;
        for (std::size_t i=0;i<schedule.heart_registrations.size();++i) {
            const auto* period=active_heart_period(i);
            if (!period) continue;
            const auto& entry=schedule.heart_registrations[i];
            const auto& profile=data.candidates[entry.profile];
            const double distance=nautical_miles(recovering.location,profile.location);
            const int classification=heart_allocation::priority(recovering,profile,period->status,distance);
            if (classification<=0) continue;
            if (!entry.allows_donor_size(recovering)) { ++run.heart_size_excluded; continue; }
            if (out.heart_offers.is_open() && (can_offer_heart_kidney(index,entry,*period,distance,side) ||
                    can_offer_heart_kidney(index,entry,*period,distance,1-side))) ++run.heart_kidney_at_match;
            ranked.emplace_back(classification,-(period->credited+now-period->start),i,period->status);
        }
        std::sort(ranked.begin(),ranked.end());
        run.live_heart_ranked=static_cast<int>(ranked.size());
        int rank=0;
        for (const auto& [classification,negative_wait,position,status]:ranked) {
            const auto& registration=schedule.heart_registrations[position];
            offers.push_back({registration.kidney_listing,data.candidates[registration.profile].center,side,
                CompanionOrgan::heart,status>=7,false,static_cast<double>(status),
                schedule.heart_program_proceed,schedule.heart_patient_accept,
                schedule.heart_program_delay,schedule.heart_patient_delay,false,false,++rank,-1,position,classification});
        }
    }

    void generate_lung_matches(int index) {
        if (!generates_lung_match(index)) return;
        auto& run=allocations[index];
        run.available_lungs=schedule.arrivals[index].lung_sides;
        const auto& recovering=donor(index);
        auto& offers=append_to_combined_match(run);
        std::vector<std::tuple<double,Time,int>> ranked;
        for (std::size_t i=0;i<schedule.lung_registrations.size();++i) {
            const auto* period=active_lung_period(i);
            if (!period) continue;
            const auto& entry=schedule.lung_registrations[i];
            const auto& profile=data.candidates[entry.profile];
            if (!entry.select_lungs(run.available_lungs) || !lung_allocation::compatible(recovering,profile,*period)) continue;
            const double distance=nautical_miles(recovering.location,profile.location);
            ranked.emplace_back(-lung_score(entry,*period,distance),entry.listed,i);
        }
        std::sort(ranked.begin(),ranked.end());
        run.live_lung_ranked=static_cast<int>(ranked.size());
        const int side=draw(key(index,0,260))<schedule.first_kidney_left[1] ? 0 : 1;
        int rank=0;
        for (const auto& [negative_score,listed,position]:ranked) {
            const auto& entry=schedule.lung_registrations[position];
            offers.push_back({entry.kidney_listing,data.candidates[entry.profile].center,side,CompanionOrgan::lung,
                entry.pediatric_at_listing,false,-negative_score,schedule.lung_program_proceed,
                schedule.lung_patient_accept,schedule.lung_program_delay,schedule.lung_patient_delay,
                false,false,++rank,-1,position});
        }
    }

    std::pair<std::vector<CombinedOffer>,int> rank_liver_offers(int index,bool remainder,bool hospital=false) const {
        const auto& recovering=donor(index);
        struct Row {
            int position, classification, match, score, diagnosis_points;
            Time score_wait, total_wait;
            bool urgent, pediatric, exception, mandatory;
        };
        std::vector<Row> ranked;
        for (std::size_t i=0;i<schedule.liver_registrations.size();++i) {
            const auto* period=active_liver_period(i);
            if (!period) continue;
            const auto& entry=schedule.liver_registrations[i];
            const auto& profile=data.candidates[entry.profile];
            const double distance=companion_distance(recovering,CompanionOrgan::liver,profile.location);
            const int classification=liver_allocation::classification(recovering,profile,entry,*period,distance,now,remainder);
            const int match=liver_allocation::blood_match(recovering,profile,*period);
            if (!classification && (!hospital || !match)) continue;
            ranked.push_back({static_cast<int>(i),classification ? classification : 1000,match,period->score,
                period->diagnosis_points+liver_allocation::urgent_blood_points(recovering,profile,match),
                period->score_wait+now-period->start,period->total_wait+now-period->start,
                period->urgent(),entry.pediatric_at_listing,period->exception,
                entry.kidney_listing>=0 && liver_allocation::mandatory_kidney(entry,*period,distance)});
        }
        std::ranges::stable_sort(ranked,{},&Row::classification);
        for (auto first=ranked.begin();first!=ranked.end();) {
            auto last=std::find_if(first,ranked.end(),[&](const Row& row){ return row.classification!=first->classification; });
            if (first->urgent) {
                const auto count=last-first;
                std::ranges::stable_sort(first,last,std::greater{},&Row::score_wait);
                auto waiting_rank=count;
                for (auto row=first;row!=last;++row) {
                    if (row!=first && row->score_wait!=std::prev(row)->score_wait) waiting_rank=last-row;
                    row->score=static_cast<int>(count*row->diagnosis_points+10*waiting_rank);
                }
                std::sort(first,last,[](const Row& a,const Row& b) {
                    return std::tuple{-a.score,-a.score_wait,a.position}<std::tuple{-b.score,-b.score_wait,b.position};
                });
            } else {
                std::sort(first,last,[](const Row& a,const Row& b) {
                    return std::tuple{-a.score,-a.match,!a.pediatric,a.exception,-a.score_wait,-a.total_wait,a.position}<
                           std::tuple{-b.score,-b.match,!b.pediatric,b.exception,-b.score_wait,-b.total_wait,b.position};
                });
            }
            first=last;
        }
        const int side=draw(key(index,0,264))<schedule.first_kidney_left[1] ? 0 : 1;
        int rank=0, last_mandatory=0;
        std::vector<CombinedOffer> offers;
        offers.reserve(ranked.size());
        for (const auto& row:ranked) {
            const auto& entry=schedule.liver_registrations[row.position];
            offers.push_back({entry.kidney_listing,data.candidates[entry.profile].center,side,CompanionOrgan::liver,
                entry.pediatric_at_listing,false,static_cast<double>(row.classification),schedule.liver_program_proceed,
                schedule.liver_patient_accept,schedule.liver_program_delay,schedule.liver_patient_delay,
                false,schedule.discretionary_liver_kidney,++rank,-1,row.position,0,remainder});
            if (row.mandatory && (!remainder || schedule.liver_remainder_willing.contains(entry.profile)))
                last_mandatory=rank;
        }
        return {std::move(offers),last_mandatory};
    }

    void generate_liver_matches(int index) {
        if (!generates_liver_match(index)) return;
        auto& run=allocations[index];
        auto [ranked,last_mandatory]=rank_liver_offers(index,false);
        run.live_liver_ranked=static_cast<int>(ranked.size());
        run.last_mandatory_liver_rank=last_mandatory;
        auto& offers=append_to_combined_match(run);
        offers.insert(offers.end(),ranked.begin(),ranked.end());
    }

    int available_heart_lung(int index,const std::pair<int,int>& registrations) const {
        const auto& run=allocations[index];
        const int mask=schedule.arrivals[donor_id(index)].companion_recovery;
        if (mask<0 || (mask&3)!=3 || !run.available_lungs ||
            (run.combined_organs_committed&(1u<<static_cast<int>(CompanionOrgan::heart)))) return 0;
        if (!active_heart_period(registrations.first) ||
            !schedule.heart_registrations[registrations.first].allows_donor_size(donor(index))) return 0;
        const auto* lung=active_lung_period(registrations.second);
        if (!lung) return 0;
        const auto& entry=schedule.lung_registrations[registrations.second];
        if (!lung_allocation::compatible(donor(index),data.candidates[entry.profile],*lung)) return 0;
        if (schedule.thoracic_liver_registrations.contains(entry.profile) &&
            thoracic_liver_at_offer(index,entry.profile,CompanionOrgan::lung,true,
                nautical_miles(donor(index).location,data.candidates[entry.profile].location))<0) return 0;
        return entry.select_lungs(run.available_lungs);
    }

    bool heart_lung_reviewed(const Allocation& run,int profile) const {
        return std::ranges::find(run.reviewed_heart_lung,profile)!=run.reviewed_heart_lung.end();
    }

    struct LiveCompanionChoice {
        bool kidney;
        int lungs = 0;
        bool heart_lung = false;
        int liver = -1;
    };

    std::optional<LiveCompanionChoice> live_heart_lung_choice(int index,const CombinedOffer& offer,
            const std::pair<int,int>& registrations,double distance,int side) const {
        const auto& run=allocations[index];
        const int lungs=available_heart_lung(index,registrations);
        if (!lungs) return std::nullopt;
        const auto& heart_entry=schedule.heart_registrations[registrations.first];
        const auto& lung_entry=schedule.lung_registrations[registrations.second];
        const auto& heart=*active_heart_period(registrations.first);
        const auto& lung=*active_lung_period(registrations.second);
        const double cas=lung_score(lung_entry,lung,distance);
        if (offer.organ==CompanionOrgan::heart) {
            if (heart.status!=offer.priority) return std::nullopt;
        } else if (!run.priority_lung_end || run.combined_cursor<=run.priority_lung_start ||
                   run.combined_cursor>run.priority_lung_end || cas<25) {
            return std::nullopt;
        }
        return LiveCompanionChoice{can_offer_heart_kidney(index,heart_entry,heart,distance,side) ||
            (lung_allocation::kidney_priority(lung_entry,lung,cas) &&
             can_offer_companion_kidney(index,CompanionOrgan::lung,lung_entry.kidney_listing,side)),lungs,true};
    }

    std::optional<LiveCompanionChoice> live_companion_choice(int index,const CombinedOffer& offer,
                                                             double distance,int side) const {
        const auto& run=allocations[index];
        const auto position=offer.companion_registration;
        if (offer.organ!=CompanionOrgan::liver && !schedule.heart_lung_registrations.empty()) {
            const auto joint=schedule.heart_lung_registrations.find(live_companion_profile(offer));
            if (joint!=schedule.heart_lung_registrations.end())
                return live_heart_lung_choice(index,offer,joint->second,distance,side);
        }
        if (offer.organ==CompanionOrgan::heart) {
            const auto* period=active_heart_period(position);
            if (!period || period->status!=offer.priority ||
                (run.combined_organs_committed&(1u<<static_cast<int>(CompanionOrgan::heart)))) return std::nullopt;
            return LiveCompanionChoice{can_offer_heart_kidney(index,schedule.heart_registrations[position],*period,distance,side)};
        }
        if (offer.organ==CompanionOrgan::liver) {
            const auto& entry=schedule.liver_registrations[position];
            const auto* period=active_liver_period(position);
            if (!period || schedule.thoracic_liver_registrations.contains(entry.profile) ||
                (!offer.liver_remainder && (run.combined_organs_committed&(1u<<static_cast<int>(CompanionOrgan::liver)))))
                return std::nullopt;
            if (offer.liver_remainder && run.split_liver->hospital)
                return liver_allocation::blood_match(donor(index),data.candidates[entry.profile],*period) ?
                    std::optional{LiveCompanionChoice{false}} : std::nullopt;
            if (liver_allocation::classification(donor(index),data.candidates[entry.profile],entry,*period,distance,now,
                                                offer.liver_remainder)!=offer.priority)
                return std::nullopt;
            const int last_mandatory=offer.liver_remainder ? run.split_liver->last_mandatory_rank : run.last_mandatory_liver_rank;
            const bool discretionary=offer.continue_combined && offer.match_rank>=last_mandatory;
            return LiveCompanionChoice{liver_kidney_priority(entry,*period,distance,discretionary) &&
                can_offer_companion_kidney(index,CompanionOrgan::liver,entry.kidney_listing,side)};
        }
        const auto& entry=schedule.lung_registrations[position];
        const auto* period=active_lung_period(position);
        if (!period || !lung_allocation::compatible(donor(index),data.candidates[entry.profile],*period)) return std::nullopt;
        const auto lungs=entry.select_lungs(run.available_lungs);
        if (!lungs) return std::nullopt;
        const bool kidney=lung_allocation::kidney_priority(entry,*period,lung_score(entry,*period,distance)) &&
            can_offer_companion_kidney(index,CompanionOrgan::lung,entry.kidney_listing,side);
        return LiveCompanionChoice{kidney,lungs};
    }

    int thoracic_liver_at_offer(int index,int profile,CompanionOrgan source,bool heart_lung,double distance,
                                bool mandatory_only=false) const {
        const auto& run=allocations[index];
        const auto found=schedule.thoracic_liver_registrations.find(profile);
        if (found==schedule.thoracic_liver_registrations.end()) return -1;
        const auto& link=found->second;
        const int mask=schedule.arrivals[donor_id(index)].companion_recovery;
        if (mask<0 || !(mask&companion_recovery_bit(CompanionOrgan::liver)) ||
            (run.combined_organs_committed&(1u<<static_cast<int>(CompanionOrgan::liver)))) return -1;
        const auto* liver=active_liver_period(link.liver);
        if (!liver || !liver_allocation::blood_match(donor(index),data.candidates[profile],*liver)) return -1;
        if (!heart_lung && (source==CompanionOrgan::heart ? link.heart<0 : link.lung<0)) return -1;
        if (schedule.discretionary_thoracic_liver && !mandatory_only) return link.liver;
        if (heart_lung || source==CompanionOrgan::heart) {
            const int position=heart_lung ? schedule.heart_lung_registrations.at(profile).first : link.heart;
            const auto* status=active_heart_period(position);
            if (status && distance<=500 && (status->status<=3 || status->status>=7)) return link.liver;
        }
        if (heart_lung || source==CompanionOrgan::lung) {
            const int position=heart_lung ? schedule.heart_lung_registrations.at(profile).second : link.lung;
            const auto* status=active_lung_period(position);
            if (status && lung_score(schedule.lung_registrations[position],*status,distance)>=25) return link.liver;
        }
        return -1;
    }

    bool live_companion_offer_eligible(int index,const CombinedOffer& offer,double distance,int side,bool recheck) {
        auto& run=allocations[index];
        auto choice=live_companion_choice(index,offer,distance,side);
        if (!choice) return false;
        if (choice->heart_lung && !recheck && heart_lung_reviewed(run,live_companion_profile(offer))) return false;
        if (offer.organ!=CompanionOrgan::liver && !schedule.thoracic_liver_registrations.empty()) {
            const auto profile=live_companion_profile(offer);
            if (schedule.thoracic_liver_registrations.contains(profile)) {
                choice->liver=thoracic_liver_at_offer(index,profile,offer.organ,choice->heart_lung,distance);
                if (choice->liver<0) return false;
                const auto& entry=schedule.liver_registrations[choice->liver];
                const auto& period=*active_liver_period(choice->liver);
                const double liver_distance=companion_distance(donor(index),CompanionOrgan::liver,
                                                               data.candidates[entry.profile].location);
                choice->kidney=choice->kidney ||
                    (liver_allocation::mandatory_kidney(entry,period,liver_distance) &&
                     can_offer_companion_kidney(index,CompanionOrgan::liver,entry.kidney_listing,side));
            }
        }
        if (offer.listing>=0 && registrations[offer.listing].combined_only && !choice->kidney) return false;
        if (recheck)
            return choice->lungs==run.offered_lungs && choice->liver==run.offered_liver_registration &&
                (!run.live_companion_pair || choice->kidney);
        run.offered_lungs=choice->lungs;
        run.live_heart_lung_offer=choice->heart_lung;
        run.live_companion_pair=choice->kidney;
        run.offered_liver_registration=choice->liver;
        return true;
    }

    bool generates_pancreas_match(int index) const {
        const int mask=schedule.arrivals[index].companion_recovery;
        return (!schedule.isolated_pancreas_registrations.empty() ||
                (!schedule.kidney_pancreas_registrations.empty() && !allocations[index].en_bloc)) &&
            mask>=0 && (mask&companion_recovery_bit(CompanionOrgan::pancreas));
    }

    bool isolated_active(int position) const {
        const auto& entry=schedule.isolated_pancreas_registrations[position];
        return now>=entry.active_from && now<entry.inactive_from && !isolated_pancreas_assigned[position];
    }

    int isolated_pancreas_class(int index,int position,double distance) const {
        const auto& d=donor(index);
        const auto& entry=schedule.isolated_pancreas_registrations[position];
        const auto& c=data.candidates[entry.profile];
        const auto flags=combined_antigens(index,entry.profile);
        if ((flags&17) || (d.marks[4] && !(c.consent[7] && c.consent[8]))) return 0;
        return entry.islet ? islet_class(d,c,distance) : kidney_pancreas_class(d,c,flags&2,distance,true);
    }

    int live_companion_profile(const CombinedOffer& offer) const {
        const int position=offer.companion_registration;
        if (offer.organ==CompanionOrgan::heart) return schedule.heart_registrations[position].profile;
        if (offer.organ==CompanionOrgan::lung) return schedule.lung_registrations[position].profile;
        return schedule.liver_registrations[position].profile;
    }

    const Candidate& combined_candidate(const CombinedOffer& offer) const {
        if (offer.companion_registration>=0) return data.candidates[live_companion_profile(offer)];
        if (offer.isolated_registration>=0)
            return data.candidates[schedule.isolated_pancreas_registrations[offer.isolated_registration].profile];
        return candidate(offer.listing);
    }

    bool zero_mismatch_pancreas_entry(int index,const CombinedOffer& offer) const {
        if (offer.organ!=CompanionOrgan::pancreas) return false;
        if (offer.isolated_registration<0) return combined_antigens(index,current_profile(offer.listing))&2;
        const auto& entry=schedule.isolated_pancreas_registrations[offer.isolated_registration];
        return !entry.islet && (combined_antigens(index,entry.profile)&2);
    }

    void generate_pancreas_matches(int index) {
        auto& run=allocations[index];
        if (!generates_pancreas_match(index)) return;
        const auto& donor_profile=donor(index);
        const auto& settings=*schedule.live_kidney_pancreas;
        if (auto timing=schedule.zero_mismatch_pancreas_procurement.find(index);
            timing!=schedule.zero_mismatch_pancreas_procurement.end())
            run.pancreas_zero_deadline=timing->second+8*hour;
        std::vector<std::tuple<int,double,Time,int,int>> ranked;
        for (const auto& entry:schedule.kidney_pancreas_registrations) {
            if (run.en_bloc || !available(entry.listing)) continue;
            const int profile=current_profile(entry.listing);
            const auto& c=data.candidates[profile];
            const auto flags=combined_antigens(index,profile);
            const double cpra=kidney_cpra(entry.listing,c);
            if (!combined_compatible(CompanionOrgan::pancreas,donor_profile,c,flags,cpra)) continue;
            const double distance=companion_distance(donor_profile,CompanionOrgan::pancreas,c.location);
            const int classification=kidney_pancreas_class(donor_profile,c,flags&2,distance,false,cpra);
            if (classification>4 && !settings.continue_combined && !(run.pancreas_zero_deadline && (flags&2))) continue;
            const Time waiting=entry.qualified_since==zero_waiting_credit ? 0 : now-entry.qualified_since;
            double points=kidney_pancreas_points(waiting,distance);
            ranked.emplace_back(classification,-points,registrations[entry.listing].listed_at,entry.listing,-1);
        }
        for (std::size_t i=0;i<schedule.isolated_pancreas_registrations.size();++i) {
            if (!isolated_active(i)) continue;
            const auto& entry=schedule.isolated_pancreas_registrations[i];
            const auto& c=data.candidates[entry.profile];
            const double distance=companion_distance(donor_profile,CompanionOrgan::pancreas,c.location);
            const int classification=isolated_pancreas_class(index,i,distance);
            if (classification>0) ranked.emplace_back(classification,-kidney_pancreas_points(now-entry.listed,distance),entry.listed,-1,i);
        }
        std::sort(ranked.begin(),ranked.end());
        auto& offers=append_to_combined_match(run);
        const int preference=draw(key(index,0,246))<schedule.first_kidney_left[1] ? 0 : 1;
        int rank=0;
        for (const auto& entry:ranked) {
            const int listing=std::get<3>(entry);
            const int isolated=std::get<4>(entry);
            const auto& c=isolated>=0 ? data.candidates[schedule.isolated_pancreas_registrations[isolated].profile]
                                     : candidate(listing);
            run.live_kidney_pancreas_ranked+=isolated<0;
            const bool zero_priority=isolated<0 && run.pancreas_zero_deadline &&
                (combined_antigens(index,current_profile(listing))&2);
            offers.push_back({listing,c.center,preference,CompanionOrgan::pancreas,false,false,0,
                 settings.program_proceed,settings.patient_accept,settings.program_reply_after,settings.patient_reply_after,
                 false,settings.continue_combined || zero_priority,++rank,isolated});
        }
    }

    void order_initial_zero_mismatch(int index) {
        auto& run=allocations[index];
        if (!run.pancreas_zero_deadline) return;
        const auto& offers=*run.combined_candidates;
        auto& order=run.combined_order;
        // Generated pancreas entries follow any other organ plans. Preserve the Policy 11
        // ranking within the initial subgroup and within the remaining pancreas entries.
        auto first=std::find_if(order.begin(),order.end(),[&](std::size_t row) {
            return offers[row].organ==CompanionOrgan::pancreas;
        });
        std::vector<std::size_t> initial, remaining;
        for (auto entry=first;entry!=order.end();++entry) {
            if (initial.size()<10 && zero_mismatch_pancreas_entry(index,offers[*entry]))
                initial.push_back(*entry);
            else remaining.push_back(*entry);
        }
        if (initial.empty()) return;
        run.pancreas_zero_begin=first-order.begin();
        auto next=std::copy(initial.begin(),initial.end(),first);
        std::copy(remaining.begin(),remaining.end(),next);
        run.pancreas_zero_end=next-order.begin();
    }

    void order_combined_offers(int index) {
        auto& run=allocations[index];
        generate_heart_matches(index);
        generate_lung_matches(index);
        generate_liver_matches(index);
        generate_pancreas_matches(index);
        const auto& offers=*run.combined_candidates;
        auto& order=run.combined_order;
        order.resize(offers.size());
        std::iota(order.begin(),order.end(),0);
        // Preserve the OPO's order across organ offers. Within each abdominal
        // list, place the policy classifications ahead of discretionary offers.
        for (auto organ:{CompanionOrgan::liver,CompanionOrgan::pancreas}) {
            std::vector<std::size_t> positions;
            std::vector<std::pair<int,std::size_t>> priority;
            const auto& d=donor(index);
            for (std::size_t i=0;i<offers.size();++i) {
                const auto& offer=offers[i];
                if (offer.organ!=organ || offer.companion_registration>=0) continue;
                const auto& candidate=combined_candidate(offer);
                const double distance=companion_distance(d,offer.organ,candidate.location);
                positions.push_back(i);
                int classification=offer.isolated_registration>=0 ? isolated_pancreas_class(index,offer.isolated_registration,distance)
                    : offer.priority_class(d,candidate,combined_antigens(index,current_profile(offer.listing))&2,distance,
                                           kidney_cpra(offer.listing,candidate));
                priority.emplace_back(classification,i);
            }
            std::sort(priority.begin(),priority.end());
            for (std::size_t i=0;i<positions.size();++i) order[positions[i]]=priority[i].second;
        }
        order_initial_zero_mismatch(index);
        if (!offer_lung_liver_first(index)) order_heart_lung(index);
    }

    bool offer_lung_liver_first(int index) {
        auto& run=allocations[index];
        const int mask=schedule.arrivals[index].companion_recovery;
        if (!schedule.prefer_lung_liver || schedule.thoracic_liver_registrations.empty() ||
            mask<0 || (mask&7)!=7 || !run.live_heart_ranked || !run.live_lung_ranked) return false;
        // A specified independent-list choice cannot displace heart–lung priority.
        for (const auto& [profile,link]:schedule.heart_lung_registrations)
            if (available_heart_lung(index,link)) return false;
        const auto& offers=*run.combined_candidates;
        auto& order=run.combined_order;
        const auto first=std::find_if(order.begin(),order.end(),[&](std::size_t j) {
            return offers[j].companion_registration>=0 && offers[j].organ==CompanionOrgan::heart;
        });
        if (first==order.end()) return false;
        auto lung=first+run.live_heart_ranked, end=lung+run.live_lung_ranked;
        const auto mandatory=[&](std::size_t j) {
            const auto& offer=offers[j];
            const int profile=live_companion_profile(offer);
            const auto distance=nautical_miles(donor(index).location,data.candidates[profile].location);
            return thoracic_liver_at_offer(index,profile,offer.organ,false,distance,true)>=0 &&
                live_companion_choice(index,offer,distance,offer.side).has_value();
        };
        const auto chosen=std::find_if(lung,end,mandatory);
        if (chosen==end || !std::any_of(first,lung,mandatory)) return false;
        std::rotate(first,lung,chosen+1);
        return true;
    }

    static int first_heart_phase_cutoff(const Donor& donor) {
        return donor.age_months<18*12 ? 12 : 4;
    }

    void order_heart_lung(int index) {
        auto& run=allocations[index];
        const int mask=schedule.arrivals[index].companion_recovery;
        if (schedule.heart_lung_registrations.empty() || mask<0 || (mask&3)!=3 || !run.available_lungs) return;
        const auto& offers=*run.combined_candidates;
        auto& order=run.combined_order;
        const auto first=std::find_if(order.begin(),order.end(),[&](std::size_t j) {
            const auto& row=offers[j];
            return row.companion_registration>=0 && (row.organ==CompanionOrgan::heart || row.organ==CompanionOrgan::lung);
        });
        if (first==order.end()) return;
        auto lung_start=first+run.live_heart_ranked;
        auto heart_late=std::find_if(first,lung_start,[&](std::size_t j) {
            return offers[j].heart_classification>first_heart_phase_cutoff(donor(index));
        });
        auto lung_end=lung_start;
        for (auto row=lung_start;row!=lung_start+run.live_lung_ranked && offers[*row].priority>=25;++row) {
            const int profile=live_companion_profile(offers[*row]);
            auto joint=schedule.heart_lung_registrations.find(profile);
            if (joint!=schedule.heart_lung_registrations.end() && available_heart_lung(index,joint->second)) lung_end=row+1;
        }
        if (lung_end==lung_start) return;
        run.priority_lung_start=heart_late-order.begin();
        run.priority_lung_end=run.priority_lung_start+(lung_end-lung_start);
        run.late_heart_end=lung_end-order.begin();
        std::rotate(heart_late,lung_start,lung_end);
        for (std::size_t row=run.priority_lung_start;row<run.priority_lung_end;++row)
            if (schedule.heart_lung_registrations.contains(live_companion_profile(offers[order[row]])))
                run.priority_heart_lung_positions.push_back(row);
    }

    void finish_priority_lung_if_exhausted(int index) {
        auto& run=allocations[index];
        auto& order=run.combined_order;
        const auto cursor=run.combined_cursor;
        if (!run.priority_lung_end || cursor<run.priority_lung_start || cursor>=run.priority_lung_end) return;
        const auto& offers=*run.combined_candidates;
        for (auto row:run.priority_heart_lung_positions) {
            if (row<cursor) continue;
            const int profile=live_companion_profile(offers[order[row]]);
            if (heart_lung_reviewed(run,profile)) continue;
            const auto& registrations=schedule.heart_lung_registrations.at(profile);
            if (available_heart_lung(index,registrations)) {
                const auto& entry=schedule.lung_registrations[registrations.second];
                const auto& period=*active_lung_period(registrations.second);
                const double distance=nautical_miles(donor(index).location,data.candidates[profile].location);
                if (lung_score(entry,period,distance)>=25) return;
            }
        }
        // The remaining lung-alone reviews follow the late heart reviews.
        std::rotate(order.begin()+cursor,order.begin()+run.priority_lung_end,order.begin()+run.late_heart_end);
        run.priority_lung_end=0;
    }

    bool combined_eligible(int index,const CombinedOffer& offer,double distance,int side) const {
        const auto& run=allocations[index];
        if (run.combined_organs_committed & (1<<static_cast<int>(offer.organ))) return false;
        if (offer.isolated_registration>=0) return isolated_active(offer.isolated_registration);
        if (run.slots[side]!=Slot::open || !kidney_eligible(offer.listing,offer.organ) || people[person(offer.listing)].busy() ||
            !run.combined_blocks_kidney) return false;
        const auto& d=donor(index);
        const int profile=current_profile(offer.listing);
        const auto& c=data.candidates[profile];
        const auto flags=combined_antigens(index,profile);
        const double cpra=kidney_cpra(offer.listing,c);
        return combined_compatible(offer.organ,d,c,flags,cpra) && offer.priority_class(d,c,flags&2,distance,cpra)>0;
    }

    bool planned_liver_split(int index,const CombinedOffer& offer) const {
        if (schedule.split_liver_plans.empty() || offer.organ!=CompanionOrgan::liver ||
            offer.companion_registration<0 || offer.liver_remainder) return false;
        const auto plan=schedule.split_liver_plans.find(donor_id(index));
        return plan!=schedule.split_liver_plans.end() &&
            plan->second.primary_profile==live_companion_profile(offer);
    }

    bool can_later_companion_offer_use_kidney(int index,const CombinedOffer& offer) const {
        const auto& run=allocations[index];
        if (!offer.liver_remainder && (run.combined_organs_committed&(1u<<static_cast<int>(offer.organ)))) return false;
        if (run.split_liver && offer.organ==CompanionOrgan::liver) return false;
        if (offer.companion_registration<0 || planned_liver_split(index,offer)) return true;
        if (offer.listing<0 || run.en_bloc) return false;
        if (offer.organ==CompanionOrgan::lung) return true;
        if (offer.organ==CompanionOrgan::heart &&
            (schedule.heart_lung_registrations.contains(live_companion_profile(offer)) ||
             schedule.thoracic_liver_registrations.contains(live_companion_profile(offer)))) return true;

        // A later period can qualify by the time review starts. Check its fixed
        // priority conditions here, and leave current kidney availability to review.
        const double distance=companion_distance(donor(index),offer.organ,combined_candidate(offer).location);
        if (offer.organ==CompanionOrgan::heart) {
            const auto& entry=schedule.heart_registrations[offer.companion_registration];
            return std::ranges::any_of(entry.periods,[&](const auto& period) {
                return period.end>now && period.start<run.expiry && period.status==offer.priority &&
                    heart_kidney_priority(period,distance);
            });
        }
        const auto& entry=schedule.liver_registrations[offer.companion_registration];
        const bool discretionary=offer.continue_combined && offer.match_rank>=run.last_mandatory_liver_rank;
        return std::ranges::any_of(entry.periods,[&](const auto& period) {
            return period.end>now && period.start<run.expiry && liver_kidney_priority(entry,period,distance,discretionary);
        });
    }

    bool later_combined_kidney_possible(int index) const {
        const auto& run=allocations[index];
        const auto& offers=*run.combined_candidates;
        return std::any_of(run.combined_order.begin()+run.combined_cursor,run.combined_order.end(),
            [&](std::size_t j) { return can_later_companion_offer_use_kidney(index,offers[j]); });
    }

    void rank_liver_remainder(int index) {
        auto& run=allocations[index];
        auto& split=*run.split_liver;
        split.hospital=now>=split.procurement_start;
        split.hospital_started|=split.hospital;
        auto [ranked,last_mandatory]=rank_liver_offers(index,true,split.hospital);
        split.last_mandatory_rank=last_mandatory;
        split.positions.clear();
        split.cursor=0;
        auto& offers=*run.live_combined_candidates;
        for (const auto& offer:ranked) {
            const int profile=live_companion_profile(offer);
            const auto willing=schedule.liver_remainder_willing.find(profile);
            if (willing==schedule.liver_remainder_willing.end() ||
                (split.hospital && offer.center!=split.primary_center && !willing->second) ||
                std::ranges::find(split.declined,schedule.liver_registrations[offer.companion_registration].recipient)!=
                    split.declined.end()) continue;
            split.positions.push_back(static_cast<int>(offers.size()));
            offers.push_back(offer);
        }
    }

    bool next_liver_remainder_offer(int index) {
        auto& run=allocations[index];
        if (!run.split_liver || run.split_liver->remainder_assigned) return false;
        auto& split=*run.split_liver;
        if (!split.hospital_started && now>=split.procurement_start) rank_liver_remainder(index);
        while (split.cursor<split.positions.size()) {
            const int position=split.positions[split.cursor++];
            const auto& offer=(*run.combined_candidates)[position];
            const double distance=companion_distance(donor(index),offer.organ,combined_candidate(offer).location);
            const int side=run.slots[offer.side]==Slot::open ? offer.side : 1-offer.side;
            if (!live_companion_offer_eligible(index,offer,distance,side,false)) continue;
            if (split.hospital) {
                ++run.liver_segment_hospital_offers;
                if (run.combined_blocks_kidney && !later_combined_kidney_possible(index))
                    open_kidney_only_match(index,true,true);
            } else ++run.liver_segment_opo_offers;
            run.combined_offer_side=side;
            run.combined_deadline=std::min(run.expiry,now+30*60);
            if (!split.hospital) run.combined_deadline=std::min(run.combined_deadline,split.procurement_start);
            if (run.live_companion_pair) {
                ++run.combined_primary_offers;
                record_kidney_progress(index,side,KidneyProgress::primary,false);
                log(index,Offer{offer.listing,distance,offer.match_rank},"combined_kidney_primary");
            }
            add(std::min(now+offer.program_reply_after,run.combined_deadline),Kind::combined_program_reply,index,position);
            return true;
        }
        if (!split.hospital && split.procurement_start<run.expiry) {
            if (run.combined_blocks_kidney && !later_combined_kidney_possible(index))
                open_kidney_only_match(index,true,true);
            add(split.procurement_start,Kind::split_liver_handoff,index);
            return true;
        }
        return false;
    }

    void next_combined_offer(int index) {
        auto& run=allocations[index];
        if (now<run.expiry) {
            if (next_liver_remainder_offer(index)) return;
            const auto& offers=*run.combined_candidates;
            while (run.combined_cursor<=run.combined_order.size()) {
                finish_priority_lung_if_exhausted(index);
                if (run.pancreas_zero_end && run.combined_cursor==run.pancreas_zero_end &&
                    !(run.combined_organs_committed & (1<<static_cast<int>(CompanionOrgan::pancreas))) &&
                    run.combined_blocks_kidney) {
                    run.pancreas_zero_split=true;
                    open_kidney_only_match(index,true,true);
                }
                if (run.combined_cursor==run.combined_order.size()) break;
                const auto ordinal=run.combined_cursor++;
                const int position=static_cast<int>(run.combined_order[ordinal]);
                const auto& offer=offers[position];
                const auto& d=donor(index);
                const double distance=companion_distance(d,offer.organ,combined_candidate(offer).location);
                const int side=offer.match_rank && run.slots[offer.side]!=Slot::open ? 1-offer.side : offer.side;
                if (offer.companion_registration>=0) {
                    if (!live_companion_offer_eligible(index,offer,distance,side,false)) continue;
                    if (run.live_heart_lung_offer) {
                        run.reviewed_heart_lung.push_back(live_companion_profile(offer));
                        ++run.heart_lung_offers;
                        if (!run.first_heart_lung_phase) run.first_heart_lung_phase=offer.organ==CompanionOrgan::lung ? 2 :
                            offer.heart_classification<=first_heart_phase_cutoff(d) ? 1 : 3;
                    }
                    if (run.offered_liver_registration>=0) ++run.thoracic_liver_offers;
                    if (!run.live_companion_pair && run.combined_blocks_kidney &&
                        !planned_liver_split(index,offer) && !later_combined_kidney_possible(index))
                        open_kidney_only_match(index,true,true);
                    auto& started=run.live_offer_started[static_cast<int>(offer.organ)];
                    const Time limit=started ? 30*60 : hour;
                    started=true;
                    run.combined_offer_side=side;
                    run.combined_deadline=std::min(run.expiry,now+limit);
                    if (run.live_companion_pair) {
                        if (live_heart_kidney_offer(run,offer)) ++run.heart_kidney_offer_steps[0];
                        ++run.combined_primary_offers;
                        record_kidney_progress(index,side,KidneyProgress::primary,false);
                        log(index,Offer{offer.listing,distance,offer.match_rank},"combined_kidney_primary");
                    }
                    add(std::min(now+offer.program_reply_after,run.combined_deadline),Kind::combined_program_reply,index,position);
                    return;
                }
                if (!combined_eligible(index,offer,distance,side)) continue;
                const bool zero=run.pancreas_zero_deadline && zero_mismatch_pancreas_entry(index,offer);
                const bool initial_zero=ordinal>=run.pancreas_zero_begin && ordinal<run.pancreas_zero_end;
                if (initial_zero && !zero) continue;
                if (zero && now>*run.pancreas_zero_deadline) {
                    ++run.pancreas_zero_deadline_skips;
                    continue;
                }
                run.initial_pancreas_zero_offers+=initial_zero;
                run.initial_pancreas_zero_review=initial_zero;
                if (offer.isolated_registration>=0) {
                    const bool optional=isolated_pancreas_class(index,offer.isolated_registration,distance)>4;
                    const bool later_combined=offer.continue_combined && std::any_of(
                        run.combined_order.begin()+run.combined_cursor,run.combined_order.end(),[&](std::size_t j) {
                            const auto& later=offers[j];
                            return later.organ==CompanionOrgan::pancreas && later.isolated_registration<0 && available(later.listing);
                        });
                    if (run.combined_blocks_kidney && !run.joint_release_hospital &&
                        !initial_zero && (run.en_bloc || (optional && !later_combined)))
                        open_kidney_only_match(index,true,true);
                    ++run.isolated_pancreas_reviews;
                    const Time limit=run.isolated_pancreas_tried ? 30*60 : hour;
                    run.isolated_pancreas_tried=true;
                    run.combined_deadline=std::min(run.expiry,now+limit);
                    add(std::min(now+offer.program_reply_after,run.combined_deadline),Kind::combined_program_reply,index,position);
                    return;
                }
                ++run.combined_primary_offers;
                run.combined_offer_side=side;
                record_kidney_progress(index,side,KidneyProgress::primary,false);
                const Time limit=run.primary_tried[side] ? 30*60 : hour;
                run.primary_tried[side]=true;
                run.combined_deadline=std::min(run.expiry,now+limit);
                log(index,Offer{offer.listing,distance,offer.match_rank},"combined_kidney_primary");
                add(std::min(now+offer.program_reply_after,run.combined_deadline),Kind::combined_program_reply,index,position);
                return;
            }
        }
        if (run.combined_blocks_kidney) open_kidney_only_match(index,true);
        else clear_combined_candidates(run);
    }

    CompanionOrgan accepted_companion(const Allocation& run,const CombinedOffer& offer) const {
        if (offer.companion_registration<0) return offer.organ;
        if (run.offered_liver_registration>=0) {
            if (run.live_heart_lung_offer) return CompanionOrgan::heart_lung_liver;
            return offer.organ==CompanionOrgan::heart ? CompanionOrgan::heart_liver : CompanionOrgan::lung_liver;
        }
        return run.live_heart_lung_offer ? CompanionOrgan::heart_lung : offer.organ;
    }

    void trace_liver_followup(int listing,const char* event) {
        out.liver_followup << policy.name << ',' << now << ',' << listing << ',' << event << '\n';
    }

    void confirm_liver_transplant(int position) {
        const auto& plan=schedule.liver_followup.at(position);
        const int listing=schedule.liver_registrations[position].kidney_listing;
        const int recipient=person(listing);
        if (people[recipient].exit!=Exit::waiting) return;
        auto day=std::upper_bound(plan.days.begin(),plan.days.end(),now,
            [](Time second,const Schedule::LiverFollowupDay& date){return second<date.start;});
        const auto& date=*std::prev(day);
        trace_liver_followup(listing,"liver_transplant");
        for (const int row:followup_listings_by_person[recipient]) simulated_liver_priority[row]=0;
        if (date.new_kidney_listing>=0) {
            registrations[listing].listed_at=date.new_kidney_listing;
            add(date.new_kidney_listing,Kind::register_patient,listing);
        }
        for (const auto& [start,end]:date.priority) {
            if (!plan.conditional_kidney_listing && start<registrations[listing].listed_at) continue;
            add(start,Kind::liver_safety_net,listing,1);
            add(end,Kind::liver_safety_net,listing,0);
        }
    }

    void record_live_companion_acceptance(int index,const CombinedOffer& offer) {
        auto& run=allocations[index];
        const bool with_liver=run.offered_liver_registration>=0;
        if (!schedule.liver_followup.empty() && !run.live_companion_pair) {
            const int liver=with_liver ? run.offered_liver_registration :
                offer.organ==CompanionOrgan::liver ? offer.companion_registration : -1;
            if (auto plan=schedule.liver_followup.find(liver);plan!=schedule.liver_followup.end())
                add(std::max(now+1,schedule.arrivals[donor_id(index)].clamp+plan->second.implant_delay),
                    Kind::liver_implant,liver);
        }
        if (with_liver) {
            liver_recipients_assigned.insert(schedule.liver_registrations[run.offered_liver_registration].recipient);
            run.thoracic_liver_mask=companion_recovery_bit(accepted_companion(run,offer));
            run.thoracic_liver_lung_sides=run.offered_lungs;
            if (run.live_companion_pair) ++run.thoracic_liver_kidney_assignments;
            else ++run.thoracic_liver_assignments;
            run.combined_organs_committed|=1u<<static_cast<int>(CompanionOrgan::liver);
        }
        if (run.live_heart_lung_offer) {
            const auto& joint=schedule.heart_lung_registrations.at(live_companion_profile(offer));
            heart_recipients_assigned.insert(schedule.heart_registrations[joint.first].recipient);
            lung_recipients_assigned.insert(schedule.lung_registrations[joint.second].recipient);
            run.available_lungs &= ~run.offered_lungs;
            if (!with_liver) {
                run.heart_lung_sides=run.offered_lungs;
                if (run.live_companion_pair) ++run.heart_lung_kidney_assignments;
                else ++run.heart_lung_assignments;
            }
            run.combined_organs_committed|=1u<<static_cast<int>(CompanionOrgan::heart);
            if (!run.available_lungs) run.combined_organs_committed|=1u<<static_cast<int>(CompanionOrgan::lung);
            return;
        }
        if (offer.organ==CompanionOrgan::heart) {
            heart_recipients_assigned.insert(schedule.heart_registrations[offer.companion_registration].recipient);
            if (!with_liver && !run.live_companion_pair) ++run.heart_alone_assignments;
        } else if (offer.organ==CompanionOrgan::liver) {
            liver_recipients_assigned.insert(schedule.liver_registrations[offer.companion_registration].recipient);
            if (offer.liver_remainder) {
                run.split_liver->remainder_assigned=true;
                if (run.live_companion_pair) ++run.liver_segment_kidney_assignments;
                else ++run.liver_segment_alone_assignments;
            } else if (run.live_companion_pair) ++run.liver_kidney_assignments;
            else ++run.liver_alone_assignments;
        } else {
            lung_recipients_assigned.insert(schedule.lung_registrations[offer.companion_registration].recipient);
            run.available_lungs &= ~run.offered_lungs;
            if (!with_liver) {
                if (run.live_companion_pair) {
                    ++run.lung_kidney_assignments;
                    run.lung_kidney_sides |= run.offered_lungs;
                } else {
                    ++run.lung_alone_assignments;
                    run.lung_alone_sides |= run.offered_lungs;
                }
            }
        }
        if (offer.organ!=CompanionOrgan::lung || !run.available_lungs)
            run.combined_organs_committed|=1u<<static_cast<int>(offer.organ);
    }

    bool live_heart_kidney_offer(const Allocation& run,const CombinedOffer& offer) const {
        return offer.companion_registration>=0 && offer.organ==CompanionOrgan::heart && run.live_companion_pair &&
            !run.live_heart_lung_offer && run.offered_liver_registration<0;
    }

    void combined_reply(int index,int position,bool patient) {
        auto& run=allocations[index];
        const auto offer=(*run.combined_candidates)[position];
        const int side=run.combined_offer_side;
        const auto& d=donor(index);
        const double distance=companion_distance(d,offer.organ,combined_candidate(offer).location);
        const bool heart_kidney=live_heart_kidney_offer(run,offer);
        const double chance=heart_kidney && schedule.heart_kidney_responses ? (*schedule.heart_kidney_responses)[patient] :
            (patient ? offer.patient_accept : offer.program_proceed);
        bool eligible;
        if (offer.companion_registration>=0) {
            const int purpose=offer.liver_remainder ? 271 : run.live_heart_lung_offer ? 268 :
                offer.organ==CompanionOrgan::heart ? 256 : offer.organ==CompanionOrgan::lung ? 261 : 265;
            eligible=live_companion_offer_eligible(index,offer,distance,side,true);
            if (now>=run.combined_deadline || !eligible ||
                draw(key(index,live_companion_profile(offer),purpose+patient))>=chance) {
                if (run.live_companion_pair)
                    log(index,Offer{offer.listing,distance,offer.match_rank},"combined_kidney_offer_closed");
                if (offer.liver_remainder && now<run.combined_deadline && eligible)
                    run.split_liver->declined.push_back(schedule.liver_registrations[offer.companion_registration].recipient);
                next_combined_offer(index);
                return;
            }
            if (heart_kidney) ++run.heart_kidney_offer_steps[patient ? 2 : 1];
            if (patient) {
                record_live_companion_acceptance(index,offer);
                if (planned_liver_split(index,offer)) {
                    run.split_liver=std::make_unique<SplitLiverReview>();
                    run.split_liver->primary_center=offer.center;
                    run.split_liver->procurement_start=schedule.split_liver_plans.at(donor_id(index)).procurement_start;
                    rank_liver_remainder(index);
                }
            }
            if (!run.live_companion_pair) {
                if (patient) {
                    next_combined_offer(index);
                } else {
                    add(std::min(now+offer.patient_reply_after,run.combined_deadline),Kind::combined_patient_reply,index,position);
                }
                return;
            }
        } else {
            eligible=combined_eligible(index,offer,distance,side) &&
                (!run.initial_pancreas_zero_review || zero_mismatch_pancreas_entry(index,offer));
        }
        if (offer.isolated_registration>=0) {
            const int position_in_registry=offer.isolated_registration;
            if (now>=run.combined_deadline || !eligible ||
                draw(key(index,position_in_registry,250+patient))>=chance) {
                next_combined_offer(index);
            } else if (!patient) {
                add(std::min(now+offer.patient_reply_after,run.combined_deadline),Kind::combined_patient_reply,index,position);
            } else {
                if (schedule.isolated_pancreas_registrations[position_in_registry].islet) {
                    ++run.islet_processing_assignments;
                } else {
                    ++run.pancreas_alone_assignments;
                }
                isolated_pancreas_assigned[position_in_registry]=true;
                run.isolated_pancreas_assigned_at=now;
                run.combined_organs_committed|=1<<static_cast<int>(CompanionOrgan::pancreas);
                next_combined_offer(index);
            }
            return;
        }
        if (offer.companion_registration<0 && (now>=run.combined_deadline || !eligible ||
            draw(key(index,offer.listing,230+2*(static_cast<int>(offer.organ)-1)+patient))>=chance)) {
            log(index,Offer{offer.listing,distance,offer.match_rank},"combined_kidney_offer_closed");
            next_combined_offer(index);
            return;
        }
        if (!patient) {
            ++run.combined_patient_offers;
            record_kidney_progress(index,side,KidneyProgress::actionable,false);
            Offer contact{offer.listing,distance,offer.match_rank};
            contact.combined=accepted_companion(run,offer);
            log(index,contact,"combined_kidney_patient_called");
            save_forecast_offer(index,run,side,contact);
            add(std::min(now+offer.patient_reply_after,run.combined_deadline),Kind::combined_patient_reply,index,position);
            return;
        }
        if (offer.organ==CompanionOrgan::pancreas && offer.match_rank && schedule.live_kidney_pancreas &&
            schedule.live_kidney_pancreas->continue_original_on_joint_release) {
            auto pending=std::make_unique<std::vector<CombinedOffer>>();
            for (auto next=run.combined_order.begin()+run.combined_cursor;next!=run.combined_order.end();++next) {
                auto later=(*run.combined_candidates)[*next];
                if (later.organ!=CompanionOrgan::pancreas || !later.match_rank ||
                    (later.isolated_registration<0 && person(later.listing)==person(offer.listing))) continue;
                later.side=side;
                pending->push_back(later);
            }
            std::ranges::sort(*pending,{},&CombinedOffer::match_rank);
            run.remaining_pancreas_match=std::move(pending);
        }
        auto& accepted=run.ranks.emplace_back(Offer{offer.listing,distance,offer.match_rank});
        accepted.combined=accepted_companion(run,offer);
        if (offer.companion_registration<0)
            run.combined_organs_committed|=1<<static_cast<int>(offer.organ);
        ++run.combined_acceptances;
        accept_patient(index,static_cast<int>(run.ranks.size()-1),side);
        next_combined_offer(index);
    }

    bool rank_run(int index,Location location,const std::unordered_set<int>* excluded,const char* original_rank_event="ranked",
                  bool trace_focal=true) {
        auto& run=allocations[index];
        const bool rank_held=schedule.rank_active_candidates_during_holds && !run.restored &&
            run.source_donor<0 && run.match_update==MatchUpdate::none && !run.en_bloc &&
            policy.kidney_rescue==KidneyRescuePolicy::native;
        if (!schedule.positive_donor_results.empty()) {
            run.ranking_origin=location;
            run.ranking_exclusions=excluded ? std::make_unique<std::unordered_set<int>>(*excluded) : nullptr;
        }
        const auto& d=donor(index);
        const double ranking_kdpi=run.en_bloc ? 20 : d.kdpi;
        const int rank_head_limit=!run.restored && run.source_donor<0 && run.original_kidney_match_at<0
            ? out.original_rank_head_limit : 0;
        const bool trace_urgency=out.urgency_ranks.is_open() && !run.restored && run.source_donor<0 && !run.en_bloc;
        const int urgent_class=ranking_kdpi<35 ? 7 : ranking_kdpi<=85 ? 6 : 5;
        const bool dual_classes=schedule.kidney_donor_weight(donor_id(index))>=18 && d.kdpi>=35 && both_open(run);
        const auto prior_refusals=documented_refusals.find(donor_id(index));
        const auto refused_sides=[&](int recipient) -> unsigned char {
            if (prior_refusals==documented_refusals.end()) return 0;
            const auto match=prior_refusals->second.find(recipient);
            return match==prior_refusals->second.end() ? 0 : match->second;
        };
        const int match_sides=(run.slots[0]==Slot::open || run.slots[0]==Slot::held) |
            (2*(run.slots[1]==Slot::open || run.slots[1]==Slot::held));
        auto epts_branch=schedule.epts_priority.find(policy.name);
        auto epts_background=schedule.epts_priority.find("*");
        const auto* epts=ranking_kdpi<=20 && epts_branch!=schedule.epts_priority.end() ? &epts_branch->second : nullptr;
        const auto* shared_epts=ranking_kdpi<=20 && epts_background!=schedule.epts_priority.end()
            ? &epts_background->second : nullptr;
        const auto epts_at=[&](const EPTSPriority* bands,int row) -> std::optional<bool> {
            if (!bands) return std::nullopt;
            const auto match=bands->find(row);
            if (match==bands->end()) return std::nullopt;
            const auto& timeline=match->second;
            auto next=std::upper_bound(timeline.begin(),timeline.end(),now,
                [](Time second,const auto& state){return second<state.first;});
            if (next==timeline.begin()) return std::nullopt;
            return std::prev(next)->second;
        };
        for (auto& tier:ranking) tier.entries.clear();
        int ranked_count=0;
#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
        static const KidneyTierLookup tiers;
        auto donor_key=KidneyTierLookup::donor_key(d);
#endif
        const auto donor_hospital=d.allocation_origin();
        const bool original_geography=location==donor_hospital;
        const auto national_offer=[&](Location center,double rank_distance) {
            // Policy 8.6.B uses donor-hospital distance, including on a fresh
            // Policy 8.7 match ranked by releasing-hospital distance.
            return (original_geography ? rank_distance : nautical_miles(donor_hospital,center))>250;
        };
        struct Proximity { double distance,points; bool national; };
        std::vector<Proximity> center_proximity(data.center_location.size());
        for (std::size_t c=0;c<center_proximity.size();++c) {
            double distance=nautical_miles(location,data.center_location[c]);
            center_proximity[c]={distance,rounded_local_points(distance),national_offer(data.center_location[c],distance)};
        }
        const auto* flags=antigen_flags(index);
        for (std::size_t abo=0;abo<blood.size();++abo) {
            const auto& compatibility=data.abo[d.abo][abo];
            if (compatibility[0]=='X' && compatibility[1]=='X') continue;
            const bool needs_non_a1=abo==4 && non_a1_subtype(d.abo);
            for (int i:active_by_blood[abo]) {
                const auto& listing=schedule.listings[i];
                const int refused=refused_sides(listing.person);
                if (refused && (run.en_bloc || !(match_sides&~refused))) continue;
                int profile=current_profile(i);
                auto hla=kidney_rank_antigens(index,flags,i,profile);
                const bool zero=hla&2;
                const char matched=compatibility[zero];
                if (matched=='X' || (hla&17) || (!rank_held && people[listing.person].busy()) || schedule.pancreas_only(i) ||
                    (excluded && excluded->contains(listing.person))) continue;
                const auto& c=data.candidates[profile];
                if (needs_non_a1 && !non_a1_eligible(i,c)) continue;
                const auto& state=registrations[i];
                const Time waited=now-state.listed_at;
                const auto score_age=age_at_kidney_match(c,listing,waited,now,state.modeled_return_age);
                const bool minor_at_match=score_age!=KidneyScoreAge::adult;
                if (minor_at_match && policy.kidney_rescue!=KidneyRescuePolicy::native) continue;
                if (screened(c,d,hla,minor_at_match,run.en_bloc)) continue;
                auto [distance,local_points,national]=center_proximity[c.center];
                if (data.center_varies[c.center]) {
                    distance=nautical_miles(location,c.location);
                    local_points=rounded_local_points(distance);
                    national=national_offer(c.location,distance);
                }
                Time credit_start=state.credit_start;
                bool urgent=state.urgency_since>=0 && state.urgency_since<=now;
                const bool priority=has_kidney_safety_net(i,c);
                const bool prior=prior_living_donor(i,c);
                std::optional<Time> credited;
                if (credit_start!=prepared_waiting_credit)
                    credited=credit_start==zero_waiting_credit ? 0 : now-credit_start;
                auto top_epts=epts_at(epts,i);
                if (!top_epts.has_value()) top_epts=epts_at(shared_epts,i);
                if (state.return_epts>=0 && ranking_kdpi<=20)
                    top_epts=state.return_epts<=20;
                const double class_age=state.modeled_return_age>=0 ? state.modeled_return_age
                                           : kidney_registration_age_for_classification(c,listing);
                const auto* cpra_override=reported_cpra(i);
                const double cpra=cpra_override ? cpra_override->value : c.cpra;
                const auto match_fields=[&](std::string_view kidneys) {
                    return MatchFields{ranking_kdpi,distance,cpra,class_age,top_epts ? (*top_epts ? .2 : 1.) : c.epts,
                        zero,prior,urgent,priority,matched=='I' ? "I" : "P",blood[d.abo],blood[c.abo],kidneys,minor_at_match};
                };
                Tier tier;
#ifdef KIDNEY_TIER_LOOKUP_SUPPORTED
                const auto tier_key=cpra_override ? cpra_override->tier_key : c.tier_key;
                if (!run.en_bloc && donor_key!=KidneyTierLookup::invalid_donor_key && tier_key!=KidneyTierLookup::invalid_candidate_key)
                    tier=tiers.find(donor_key,c,distance,zero,matched,minor_at_match,top_epts,urgent,
                                    priority!=c.prior_liver,prior!=c.prior,(class_age<18)!=(c.age<18),tier_key);
                else
#endif
                    tier=kidney_tier(match_fields("one"));
                if (!tier.number) continue;
                const double points=waiting_points(c,d,waited,hla,local_points,policy.distance_weight,
                                                   score_age,credited,run.en_bloc,prior,
                                                   cpra_override ? cpra_override->points : c.cpra_score);
                const auto exclusions=offer_filter_exclusions_at_match(cpra,zero,urgent,minor_at_match);
                const Time tie=now-listing.reported_tiebreak.value_or(state.listed_at);
                const auto add_rank=[&](Tier tier,bool dual) {
                    auto position=static_cast<std::size_t>(tier.number-1);
                    if (position>=ranking.size()) ranking.resize(position+1);
                    auto& group=ranking[position];
                    if (group.entries.empty()) group.urgency_sort=tier.urgency_sort;
                    const auto route=kidney_offer_route(national,zero,tier.number<=4);
                    group.entries.push_back({i,dual,opo_selects_kidney_side(zero,tier.number,ranking_kdpi),exclusions,
                        route,distance,points,
                        tier.urgency_sort && urgent ? state.urgency_accrued+now-state.urgency_since : -1,tie});
                    ++ranked_count;
                };
                add_rank(tier,false);
                if (dual_classes && !refused && c.accepts_both_kidneys) {
                    const auto dual=kidney_tier(match_fields("both"));
                    if (dual.number) add_rank(dual,true);
                }
            }
        }
        // The policy assigns one tie-breaking rule to each tier for a donor.
        run.list_size=ranked_count;
        run.ranks.reserve(ranked_count);
        bool focal_ranked=false;
        int position=0;
        std::vector<bool> minimum_bypass;
        if (!schedule.national_minimum_bypass.empty()) {
            minimum_bypass.resize(data.center_location.size());
            for (std::size_t center=0;center<minimum_bypass.size();++center)
                minimum_bypass[center]=program_minimum_bypass(index,static_cast<int>(center));
        }
        for (auto& group:ranking) {
            for (const auto& ranked:order_rank_tier(group,rank_scratch)) {
                auto& entry=run.ranks.emplace_back(Offer{
                    ranked.listing,ranked.distance,++position,ranked.dual,ranked.route,ranked.opo_selects_side,
                    ranked.filter_exclusions});
                if (position<=rank_head_limit) {
                    const char* score=reported_cpra(ranked.listing) ? "documented" : "profile";
                    const bool zero=kidney_rank_antigens(index,flags,ranked.listing,current_profile(ranked.listing))&2;
                    out.original_rank_head << policy.name << ',' << index << ',' << now << ',' << position << ','
                        << person(ranked.listing) << ',' << ranked.listing << ',' << 1+(&group-ranking.data())
                        << ',' << ranking_kdpi << ',' << kidney_cpra(ranked.listing,candidate(ranked.listing))
                        << ',' << score << ',' << zero << ',' << ranked.distance << ',' << ranked.dual
                        << ',' << ranked.points << ',' << ranked.urgency_seconds << ',' << ranked.tie << '\n';
                }
                entry.refused_sides=refused_sides(person(entry.listing));
                run.dual_entries+=entry.dual;
                run.joined_later+=registrations[entry.listing].listed_at>0;
                run.rank_hash=mix(run.rank_hash ^ mix(entry.listing+1) ^ (entry.dual ? mix(355) : 0));
                if (trace_urgency && 1+(&group-ranking.data())==urgent_class && !entry.dual && ranked.urgency_seconds>=0)
                    out.urgency_ranks << policy.name << ',' << donor_id(index) << ',' << now << ',' << entry.listing
                                      << ',' << position << ',' << urgent_class << '\n';
                if (!entrant_progress.empty()) {
                    auto& progress=entrant_progress[person(entry.listing)];
                    if (progress && run.source_donor<0 && !run.restored) {
                        progress |= entrant_progress_bit(EntrantProgress::ranked);
                        if (position<=100) progress |= entrant_progress_bit(EntrantProgress::top_100);
                        ++entrant_rank_coverage[entrant_rank_band(position)][0];
                    }
                }
                if (trace_focal && is_focal(entry.listing)) {
                    log(index,entry,run.source_donor<0 || run.match_update!=MatchUpdate::none
                        ? original_rank_event : "ranked_released_match");
                    focal_ranked=true;
                }
                if (!minimum_bypass.empty() && entry.route==OfferRoute::national_assistance) {
                    const auto& c=candidate(entry.listing);
                    apply_national_minimum(index,entry,kidney_cpra(entry.listing,c),minimum_bypass[c.center]);
                }
            }
        }
        if (focal_ranked && first_call>=0 && now>first_call) ++focal_ranked_after_call;
        return focal_ranked;
    }

    void start_notices(int index,bool schedule_expiration=true) {
        auto& run=allocations[index];
        if ((out.rank_reach.is_open() || out.first_acceptance_frontier.is_open() || out.original_rank_head_limit>0 ||
            out.rank_stage_threshold>0) &&
            !run.restored && open_offer_units(run)>0) {
            const int original=donor_id(index);
            auto& source=allocations[original];
            ++source.kidney_match_starts;
            if (original==index && source.original_kidney_match_at<0)
                source.original_kidney_match_at=now;
        }
        if (policy.kidney_rescue!=KidneyRescuePolicy::native) {
            auto& rescue=*(run.rescue=std::make_unique<KidneyRescue>());
            const auto& organ=donor(index);
            if (schedule.rescue_calibration) {
                rescue.contact_budget=schedule.rescue_calibration->sample(organ.kdpi,key(index,0,325)).contacts;
                if (schedule_expiration) add(run.expiry,Kind::expire,index);
            }
            rescue.routed=policy.kidney_rescue==KidneyRescuePolicy::kdpi_routed && organ.kdpi>=36 && organ.kdpi<=85;
            if (organ.kdpi>=36) {
                rescue.fixed_centers=rescue_center_limit(policy.kidney_rescue);
                rescue.early_save=policy.kidney_rescue==KidneyRescuePolicy::save_y4_early ||
                    policy.kidney_rescue==KidneyRescuePolicy::save_y8_early;
                rescue.reuse_centers=policy.kidney_rescue==KidneyRescuePolicy::save_y4_reuse;
                if (rescue_tail_policy(policy.kidney_rescue)) {
                    rescue.tail_maximum_primary=0.;
                    for (const auto& rank:data.decisions) {
                        for (const auto& distance:rank[kdpi_group(organ.kdpi)][organ.dcd])
                            rescue.tail_maximum_primary=std::max(rescue.tail_maximum_primary,distance.primary_yes);
                    }
                }
                if (!rescue.routed && !rescue.fixed_centers && policy.kidney_rescue!=KidneyRescuePolicy::sequential) {
                    const int multiplier=policy.kidney_rescue==KidneyRescuePolicy::save_y8_early ? 8 :
                        policy.kidney_rescue==KidneyRescuePolicy::save_y4 || policy.kidney_rescue==KidneyRescuePolicy::save_y4_tail ||
                        rescue.early_save || rescue.reuse_centers ? 4 : 1;
                    rescue.save=save_threshold(schedule.save_nonuse->lookup(organ),run.list_size,multiplier);
                }
            }
            add(std::max(now,run.ready),Kind::ready,index);
            return;
        }
        if (schedule_expiration) add(run.expiry,Kind::expire,index);
        trace_queue_wait(index,"opening");
        add(std::max(now,run.ready),Kind::ready,index);
        reschedule(index,now);
        if ((schedule.outreach_clamp_residual || out.clamp_pending_notice.is_open()) &&
            !run.restored && run.source_donor<0 && !run.en_bloc) {
            const Time clamp=schedule.arrivals[index].clamp;
            if (now<clamp && clamp<run.expiry) add(clamp,Kind::clamp_outreach_update,index);
        }
        if (policy.ranked_batch && !run.restored && run.source_donor<0 && !run.en_bloc &&
                donor(index).kdpi>=policy.ranked_batch->minimum_kdpi && run.list_size>0) {
            const auto& setting=*policy.ranked_batch;
            const auto& prior=schedule.save_nonuse->lookup(donor(index));
            const auto denominator=100LL*prior.recovered;
            const auto scaled=std::max(0LL,1LL*setting.percentile*prior.recovered-100LL*prior.unused);
            run.batch_threshold.rank=static_cast<int>((scaled*run.list_size+denominator-1)/denominator);
            run.batch_threshold.batch=std::clamp(static_cast<int>(std::lround(
                100.*setting.multiplier*prior.unused/prior.recovered)),1,setting.candidate_cap);
        }
        if (policy.cold_final_batch && run.cold_final_at<0 && !run.restored && run.source_donor<0 && !run.en_bloc &&
                donor(index).kdpi>=policy.cold_final_batch->minimum_kdpi && run.list_size>0) {
            const Time clamp=schedule.arrivals[index].clamp;
            const Time at=std::max({now,run.ready,clamp+policy.cold_final_batch->cold_seconds});
            if (at<run.expiry) {
                run.cold_final_at=at;
                add(at,Kind::advance,index);
            }
        }
        if (policy.early_opening && !run.early_opening_scheduled && !run.restored &&
            run.source_donor<0 && !run.en_bloc && donor(index).kdpi>=policy.early_opening->minimum_kdpi) {
            const Time clamp=schedule.arrivals[donor_id(index)].clamp;
            const Time at=std::max({now,run.ready,clamp+policy.early_opening->cold_seconds});
            if (at<run.expiry) {
                run.early_opening_scheduled=true;
                run.early_opening_at=at;
                add(at,Kind::advance,index);
            }
        }
        if (!schedule_expiration || !schedule.out_of_sequence || run.restored || run.source_donor>=0 || run.en_bloc)
            return;
        const auto& scenario=*schedule.out_of_sequence;
        if (scenario.after_open>=run.expiry-now) return;
        const Time review_at=std::max(run.ready,now+scenario.after_open);
        if (review_at>=run.expiry) return;
        const auto& d=donor(index);
        const int group=kdpi_group(d.kdpi);
        const double probability=scenario.probability*(scenario.donor_mix ? (*scenario.donor_mix)[2*group+d.dcd] : 1.);
        const bool scheduled=draw(allocation_key(index,0,271))<probability;
        out.out_of_sequence_consideration << policy.name << ',' << donor_id(index) << ',' << now << ','
                                          << group << ',' << d.dcd << ',' << probability << ',' << scheduled << '\n';
        if (scheduled) add(review_at,Kind::out_of_sequence_review,index);
    }

    void log_focal_arrival(int index, bool ranked, bool closed) {
        if (!schedule.trace_focal_arrivals) return;
        const auto& p=people[focal_person];
        const bool active=std::any_of(p.registrations.begin(),p.registrations.end(),
                                     [this](int row){ return registrations[row].active; });
        const char* state = closed ? "closed_on_arrival" : p.exit!=Exit::waiting ? "left_waitlist" :
            !active ? "no_active_registration" : p.busy() ? "pending_final_checks" :
            ranked ? "ranked" : "not_eligible_to_rank";
        out.events << policy.name << ',' << now << ',' << index << ",donor_open_" << state << ",-1,0," << donor(index).kdpi << '\n';
    }

    void log(int index, const Offer& o, const char* event) {
        if (is_focal(o.listing))
            out.events << policy.name << ',' << now << ',' << donor_id(index) << ',' << event << ','
                       << o.listing << ',' << o.rank << ',' << donor(index).kdpi << '\n';
    }

    void record_rank_reach(int index,const Offer& offer,RankReach stage) {
        const auto stage_index=static_cast<std::size_t>(stage);
        if (offer.out_of_sequence && out.out_of_sequence.is_open())
            log_out_of_sequence(index,offer,rank_stage_names[stage_index]);
        if ((!out.rank_reach.is_open() && !out.notice_progress.is_open() && !out.first_acceptance_frontier.is_open() &&
             out.rank_stage_threshold==0) ||
            offer.combined!=CompanionOrgan::none)
            return;
        auto& allocation=allocations[index];
        if (allocation.restored || allocation.source_donor>=0) return;
        if (out.rank_stage_threshold>0 && offer.rank>=out.rank_stage_threshold && !allocation.rank_stage_time_reported[stage_index]) {
            allocation.rank_stage_time_reported[stage_index]=true;
            out.rank_stage_times << policy.name << ',' << index << ',' << out.rank_stage_threshold << ',' << offer.rank
                                 << ',' << rank_stage_names[stage_index] << ',' << now << '\n';
        }
        if (out.first_acceptance_frontier.is_open() && allocation.first_acceptance_at<0 && !allocation.en_bloc &&
            !allocation.rescue && !offer.dual && stage<=RankReach::patient) {
            auto& rank=allocation.first_acceptance_frontier.deepest_rank[static_cast<std::size_t>(stage)];
            rank=std::max(rank,offer.rank);
        }
        if (out.rank_reach.is_open()) {
            auto& rank=allocation.highest_stage_rank[stage_index];
            rank=std::max(rank,offer.rank);
            const Time opened=allocation.original_kidney_match_at;
            if (out.rank_reach_calendar_days && opened>=0 && now>=opened &&
                now/day-opened/day<out.rank_reach_calendar_days) {
                auto& window_rank=allocation.highest_window_stage_rank[stage_index];
                window_rank=std::max(window_rank,offer.rank);
            }
        }
        if (out.notice_progress.is_open() && allocation.first_acceptance_at>=0 && sides(index)==3) {
            if (stage==RankReach::primary)
                allocation.deepest_primary_after_acceptance=std::max(allocation.deepest_primary_after_acceptance,offer.rank);
            if (stage==RankReach::patient)
                allocation.deepest_patient_call_after_acceptance=std::max(allocation.deepest_patient_call_after_acceptance,offer.rank);
        }
    }

    void log_out_of_sequence(int index,const Offer& offer,const char* event) {
        out.out_of_sequence << policy.name << ',' << donor_id(index) << ',' << now << ',' << offer.rank << ','
                            << event << ',' << candidate(offer.listing).center << ',' << offer.distance;
        if (offer.out_of_sequence) {
            out.out_of_sequence << ',' << static_cast<int>(offer.targeted_side) << ',' << offer.targeted_difficult
                                << ',' << offer.targeted_without_initial_review;
        } else out.out_of_sequence << ",,,";
        out.out_of_sequence << ',' << offer.targeted_attempt << '\n';
    }

    void mark_entrant(int index,int listing,EntrantProgress stage) {
        if (entrant_progress.empty()) return;
        auto& progress=entrant_progress[person(listing)];
        if (progress && allocations[index].source_donor<0 && !allocations[index].restored)
            progress |= entrant_progress_bit(stage);
    }

    static int entrant_rank_band(int rank) {
        return rank<=10 ? 0 : rank<=100 ? 1 : rank<=1000 ? 2 : rank<=5000 ? 3 : 4;
    }

    void save_entrant_access() {
        out.entrant_access << policy.name;
        for (unsigned stage=0; stage<static_cast<unsigned>(EntrantProgress::count);++stage)
            out.entrant_access << ',' << std::ranges::count_if(entrant_progress,
                [&](std::uint16_t stages){return (stages&(1u<<stage))!=0;});
        out.entrant_access << '\n';
        for (std::size_t i=0;i<entrant_rank_coverage.size();++i)
            out.entrant_rank_coverage << policy.name << ',' << i << ',' << entrant_rank_coverage[i][0] << ','
                                      << entrant_rank_coverage[i][1] << '\n';
        if (!out.entrant_person_access.is_open()) return;
        for (std::size_t person=0;person<entrant_progress.size();++person) {
            const auto stages=entrant_progress[person];
            if (!(stages&entrant_progress_bit(EntrantProgress::registered))) continue;
            out.entrant_person_access << policy.name << ',' << person;
            for (unsigned stage=1;stage<static_cast<unsigned>(EntrantProgress::count);++stage)
                out.entrant_person_access << ',' << ((stages&(1u<<stage))!=0);
            out.entrant_person_access << '\n';
        }
    }

    static std::size_t provisional_rank_band(int rank) {
        return std::lower_bound(provisional_rank_limits.begin(),provisional_rank_limits.end(),rank)
            -provisional_rank_limits.begin();
    }

    void stage(Allocation& a, Offer& o, Status next, ProvisionalClosure closure=ProvisionalClosure::other) {
        const bool entering=next==Status::provisional && o.status!=Status::provisional;
        const bool leaving=next!=Status::provisional && o.status==Status::provisional;
        if ((entering || leaving) && out.provisional_progress.is_open() && !a.restored &&
            a.source_donor<0 && !a.rescue && !a.en_bloc && !o.dual && o.combined==CompanionOrgan::none) {
            if (!a.provisional_progress) a.provisional_progress=std::make_unique<ProvisionalProgressByRank>();
            auto& counts=(*a.provisional_progress)[provisional_rank_band(o.rank)];
            if (entering) ++counts.entered;
            else if (next==Status::primary) ++counts.promoted;
            else if (closure==ProvisionalClosure::withdrawal) ++counts.withdrawn;
            else if (closure==ProvisionalClosure::grouped_refusal) ++counts.grouped_refused;
            else if (!registrations[o.listing].active) ++counts.closed_unavailable;
            else ++counts.closed_other;
        }
        a.pending += (next==Status::awaiting) - (o.status==Status::awaiting);
        a.provisional += (next==Status::provisional) - (o.status==Status::provisional);
        if (entering)
            a.provisional_positions.push_back(static_cast<int>(&o-a.ranks.data()));
        o.status=next;
    }
    void save_provisional_progress(int index,Time at,bool finished) {
        auto& run=allocations[index];
        if (!run.provisional_progress) return;
        std::array<std::array<int,3>,provisional_rank_limits.size()+1> awaiting{};
        for (const auto& row:run.ranks) {
            if (row.status!=Status::provisional || row.dual || row.combined!=CompanionOrgan::none) continue;
            const auto status=!registrations[row.listing].active ? 2 : people[person(row.listing)].busy() ? 1 : 0;
            ++awaiting[provisional_rank_band(row.rank)][status];
        }
        const int placed=num(run,Slot::placed), expired=num(run,Slot::expired), transferred=num(run,Slot::moved_to_new_match);
        for (std::size_t band=0;band<awaiting.size();++band) {
            const auto& counts=(*run.provisional_progress)[band];
            if (!counts.entered) continue;
            const int lower=band==0 ? 1 : provisional_rank_limits[band-1]+1;
            out.provisional_progress << policy.name << ',' << index << ',' << at << ',' << run.expiry << ',' << finished << ','
                << placed << ',' << expired << ',' << transferred << ',' << lower << ',' << counts.entered << ','
                << counts.promoted << ',' << counts.withdrawn << ',' << counts.grouped_refused << ','
                << counts.closed_unavailable << ',' << counts.closed_other
                << ',' << awaiting[band][0] << ',' << awaiting[band][1] << ',' << awaiting[band][2] << '\n';
        }
        run.provisional_progress.reset();
    }
    void close_primary_reviews(int index) {
        auto& run=allocations[index];
        for (int side=0;side<2;++side) {
            const auto& primary=run.primary[side];
            if (primary.position>=0)
                clear_primary(index,side,primary.patient_reached ? PrimaryOutcome::allocation_ended_after_contact
                                                              : PrimaryOutcome::allocation_ended_before_contact);
        }
        if (run.ranked_batch) {
            for (auto& [position,review]:run.ranked_batch->reviews) {
                if (review.position>=0) clear_primary(index,review,review.patient_reached
                    ? PrimaryOutcome::allocation_ended_after_contact : PrimaryOutcome::allocation_ended_before_contact);
            }
            run.ranked_batch.reset();
        }
    }
    void trace_original_list_closure(int index) {
        if (!out.original_list_closure.is_open()) return;
        const auto& run=allocations[index];
        if (run.restored || run.source_donor>=0 || run.en_bloc || run.rescue) return;
        constexpr std::array states{"unnotified","awaiting_initial","provisional","primary","held","already_closed","placed"};
        static_assert(states.size()==static_cast<std::size_t>(Status::placed)+1);
        struct Counts { int entries=0, deepest=0; };
        std::array<Counts,states.size()> counts{};
        for (const auto& offer:run.ranks) {
            if (offer.rank<=0 || offer.dual || offer.combined!=CompanionOrgan::none) continue;
            auto& count=counts[static_cast<std::size_t>(offer.status)];
            ++count.entries;
            count.deepest=std::max(count.deepest,offer.rank);
        }
        for (std::size_t i=0;i<states.size();++i) {
            out.original_list_closure << policy.name << ',' << index << ',' << now << ',' << run.expiry
                << ',' << num(run,Slot::placed) << ',' << num(run,Slot::expired) << ',' << num(run,Slot::moved_to_new_match)
                << ',' << states[i] << ',' << counts[i].entries << ',' << counts[i].deepest << '\n';
        }
    }
    void finish(int index) {
        auto& run=allocations[index];
        if (!run.traced_queue_wait.empty()) trace_queue_wait(index,"closed");
        trace_original_list_closure(index);
        save_provisional_progress(index,now,true);
        run.finished=true;
        if (run.rescue) {
            run.rescue->replies.clear();
            run.rescue->jobs.clear();
        }
        close_primary_reviews(index);
        run.remaining_pancreas_match.reset();
        run.earliest_program_refusal.reset();
        std::vector<Offer>().swap(run.ranks);
        std::vector<int>().swap(run.provisional_positions);
        std::vector<Contact>().swap(run.contacts);
    }
    void expire(int index) {
        auto& run=allocations[index];
        if (!run.traced_queue_wait.empty()) trace_queue_wait(index,"closed");
        const bool pair=!run.split_released_kidneys &&
                        (run.en_bloc || (run.holds[0]>=0 && run.ranks[run.holds[0]].dual));
        for (int side=0;side<(pair ? 1 : 2);++side) {
            const auto review=hepatitis_reviews.find({index,side});
            if (run.slots[side]==Slot::held && (run.accepted_clocks[side].active() || run.restored_pair_hold ||
                (schedule.rescue_calibration && run.rescue && run.accepted_at[side]>=0) ||
                (review!=hepatitis_reviews.end() && review->second.pending))) continue;
            if (run.slots[side]==Slot::held) {
                const auto& offer=run.ranks[run.holds[side]];
                int recipient=person(offer.listing);
                run.combined_releases+=offer.combined!=CompanionOrgan::none;
                clear_hold(index,side);
                wake_after_hold(recipient);
                ++run.releases;
                ++run.holds_at_allocation_stop;
            }
            if (run.slots[side]==Slot::open || run.slots[side]==Slot::held)
                run.slots[side]=Slot::expired;
        }
        if (pair) run.slots[1]=run.slots[0];
        if (num(run,Slot::held)==0) finish(index);
        else close_primary_reviews(index);
    }
    void reschedule(int index, Time earliest, WaveTiming timing=WaveTiming::planned) {
        auto& run=allocations[index];
        if (run.rescue) return;
        using Mode=Schedule::PriorityNoticeWindow::Mode;
        const auto& window=schedule.priority_notice_window;
        const bool anchored=window && window->mode==Mode::anchored && run.waves>0 &&
            !run.restored && run.source_donor<0 && !run.en_bloc;
        bool move_earlier=false;
        if (timing==WaveTiming::priority && !run.release_fixed && earliest<run.release_at) {
            move_earlier=!schedule.outreach_continuation.empty();
            if (window && (window->mode==Mode::wave || anchored)) {
                const Time clamp=schedule.arrivals[donor_id(index)].clamp;
                const Time spaced=std::max(earliest,run.last_notice_wave_at<0 ? earliest : run.last_notice_wave_at+window->spacing);
                move_earlier=earliest>=clamp+window->start_cold && spaced<clamp+window->end_cold && spaced<run.release_at;
                if (move_earlier) earliest=spaced;
            }
        }
        if ((run.release_at>=0 && !move_earlier && timing!=WaveTiming::clamp_residual) ||
            earliest>=run.expiry || run.cursor>=run.ranks.size()) return;
        if (anchored && move_earlier && run.release_anchor<0) run.release_anchor=run.release_at;
        run.release_at=earliest;
        run.release_fixed=timing==WaveTiming::restored;
        add(earliest,Kind::release,index,++run.release_token);
    }

    void update_pending_notice_at_clamp(int index) {
        auto& run=allocations[index];
        const Time planned=run.release_at;
        const bool pending=planned>now && run.last_notice_wave_at>=0 && run.last_notice_wave_at<now &&
            !run.release_fixed && run.release_anchor<0 && open_offer_units(run)>0 &&
            !run.combined_blocks_kidney && !run.sides_waiting_for_candidate_updates;
        if (pending && schedule.outreach_clamp_residual) {
            // A wave still pending at clamp was selected by its earlier gap draw.
            const auto sample=mix(allocation_key(index,0,992))%samples;
            const Time updated=now+(*schedule.outreach_clamp_residual)[donor(index).dcd][sample];
            if (updated!=planned) reschedule(index,updated,WaveTiming::clamp_residual);
        }
        if (out.clamp_pending_notice.is_open())
            out.clamp_pending_notice << policy.name << ',' << index << ',' << now << ',' << run.last_notice_wave_at << ','
                << pending << ',' << planned << ',' << run.release_at << '\n';
    }
    bool limits_provisional_interest() const {
        return schedule.outreach.empty() || !schedule.outreach_ranges.empty();
    }

    void request_backup_refill(int index) {
        // Let the next eligible rank request a first notice before starting a backup timer.
        if (allocations[index].release_at<0 && schedule.outreach_continuation.empty() && limits_provisional_interest())
            add(now,Kind::backup_refill,index);
    }

    bool enough_interested_candidates(const Allocation& run,int slots) const {
        int target=policy.provisional_target*slots;
        if (target==0) return true;
        if (run.provisional<target) return false;
        std::vector<int> counted;
        for (int position:run.provisional_positions) {
            const auto& row=run.ranks[position];
            if (row.status!=Status::provisional || !available(row.listing) || !can_notify_pair(run,row)) continue;
            if (run.dual_entries) {
                int recipient=person(row.listing);
                if (std::find(counted.begin(),counted.end(),recipient)!=counted.end()) continue;
                counted.push_back(recipient);
            }
            if (--target==0) return true;
        }
        return false;
    }

    void defer_until_hold_ends(int index,int position,WaitForHold next=WaitForHold::ranking) {
        auto& run=allocations[index];
        auto& row=run.ranks[position];
        if (row.waiting_for_hold!=WaitForHold::none) return;
        row.waiting_for_hold=next;
        waiting_for_hold[person(row.listing)].emplace_back(index,position);
        ++run.deferred_during_hold;
        log(index,row,"candidate_waiting_for_held_kidney");
    }

    void wake_after_hold(int recipient) {
        auto waiting=waiting_for_hold.extract(recipient);
        if (waiting.empty()) return;
        std::vector<int> matches;
        for (auto [index,position]:waiting.mapped()) {
            auto& match=allocations[index];
            if (match.finished || now>=match.expiry) continue;
            auto& row=match.ranks[position];
            auto next=row.waiting_for_hold;
            row.waiting_for_hold=WaitForHold::none;
            if (next==WaitForHold::program_ready || next==WaitForHold::patient_ready) {
                const auto* review=find_primary(match,position);
                if (!review || now>review->deadline || (next==WaitForHold::program_ready && now==review->deadline)) continue;
                if (available(row.listing)) count_reconsideration(index,row);
                add(now,next==WaitForHold::program_ready ? Kind::primary_reply : Kind::resume_acceptance,index,position);
                continue;
            }
            if (!can_reach_primary(row.status)) continue;
            if (row.status==Status::not_sent)
                match.cursor=std::min(match.cursor,static_cast<std::size_t>(position));
            if (available(row.listing)) count_reconsideration(index,row);
            matches.push_back(index);
        }
        std::sort(matches.begin(),matches.end());
        matches.erase(std::unique(matches.begin(),matches.end()),matches.end());
        for (int index:matches) add(now,Kind::advance,index);
    }
    void count_reconsideration(int index,const Offer& row) {
        ++allocations[index].reconsidered_after_hold;
        log(index,row,"candidate_available_after_hold");
    }

    static bool can_notify_pair(const Allocation& run,const Offer& row) {
        return !row.dual || both_open(run);
    }

    void bypass_dual(int index,Offer& row) {
        auto& run=allocations[index];
        stage(run,row,Status::no);
        ++run.dual_bypasses;
        log(index,row,"dual_kidneys_unavailable");
    }

    void skip_closed_notice_prefix(int index) {
        auto& run=allocations[index];
        while (run.cursor<run.ranks.size()) {
            auto& entry=run.ranks[run.cursor];
            if (entry.status==Status::not_sent) {
                if (!can_notify_pair(run,entry)) bypass_dual(index,entry);
                else if (available(entry.listing)) {
                    if (!bypass_offer_filter(index,entry)) break;
                }
                else if (registrations[entry.listing].active)
                    defer_until_hold_ends(index,static_cast<int>(run.cursor));
                else stage(run,entry,Status::no);
            }
            ++run.cursor;
        }
    }

    void keep_program_intervals(const Allocation& run,const OutreachRange& range,
                                std::vector<std::pair<std::size_t,int>>& selected,
                                std::array<int,outreach_quarters> counts,
                                const std::vector<int>& eligible_centers) {
        if (selected.empty()) return;
        const auto anchor=run.cursor;
        const auto quarter=[&](std::size_t pos) {
            return outreach_quarters*(pos-anchor)/range.rank_span;
        };
        struct ProgramInterval {
            std::vector<std::size_t> targets, eligible;
        };
        std::map<int,ProgramInterval> intervals;
        for (auto [pos,center]:selected) intervals[center].targets.push_back(pos);
        auto furthest=std::max_element(selected.begin(),selected.end())->first;
        for (auto pos=anchor;pos<=furthest;++pos) {
            auto interval=intervals.find(eligible_centers[pos-anchor]);
            if (interval!=intervals.end() && pos>=interval->second.targets.front() &&
                pos<=interval->second.targets.back()) interval->second.eligible.push_back(pos);
        }
        selected.clear();
        for (const auto& [center,interval]:intervals) {
            const auto& positions=interval.eligible;
            const auto size=interval.targets.size();
            auto best=positions.begin();
            if (positions.size()>size) {
                for (auto pos:interval.targets) --counts[quarter(pos)];
                auto trial=counts;
                for (auto pos=positions.begin();pos!=positions.begin()+size;++pos) ++trial[quarter(*pos)];
                const auto error=[&](const auto& totals) {
                    int sum=0;
                    for (int q=0;q<outreach_quarters;++q)
                        sum+=std::abs(totals[q]-range.candidate_positions[q]);
                    return sum;
                };
                int best_error=error(trial);
                // Keep the first eligible candidate and each center's starting
                // quarter. Within those bounds choose the contiguous range
                // closest to the wave's target counts by quarter.
                if (positions.front()!=anchor) {
                    for (auto pos=positions.begin()+1;pos<=positions.end()-size &&
                         quarter(*pos)==quarter(positions.front());++pos) {
                        --trial[quarter(*(pos-1))];
                        ++trial[quarter(*(pos+size-1))];
                        int score=error(trial);
                        if (score<best_error) {
                            best=pos;
                            best_error=score;
                        }
                    }
                }
                for (auto pos=best;pos!=best+size;++pos) ++counts[quarter(*pos)];
            }
            for (auto pos=best;pos!=best+size;++pos) selected.emplace_back(*pos,center);
        }
    }

    std::vector<std::pair<std::size_t,int>> positioned_notice(int index,const OutreachRange& range) {
        auto& run=allocations[index];
        // The four quarters are relative to the sampled span, with the next
        // eligible rank anchoring the first quarter. A short list truncates
        // its quarter boundaries, so the last candidate stays at its true offset.
        const auto anchor=run.cursor;
        const auto boundary=[&](int q) {
            return std::min(run.ranks.size(),anchor+(static_cast<std::size_t>(range.rank_span)*q+outreach_quarters-1)
                                                   /outreach_quarters);
        };
        struct ProgramCoverage {
            std::array<std::size_t,outreach_quarters> first{};
            std::array<int,outreach_quarters> counts{};
            int starts_in=-1;
        };
        const auto span=boundary(outreach_quarters)-anchor;
        std::vector<int> eligible_centers(span,-1);
        std::vector<bool> picked(span);
        std::vector<ProgramCoverage> coverage(data.center_location.size());
        std::vector<int> available_programs;
        std::size_t started=0;
        std::vector<std::pair<std::size_t,int>> selected;
        std::array<int,outreach_quarters> counts{};
        std::array<int,outreach_quarters> capacity{};

        const auto pick=[&](std::size_t pos,int center,int q) {
            picked[pos-anchor]=true;
            selected.emplace_back(pos,center);
            ++counts[q];
        };
        // Preview the current filters when selecting a group. Lower ranks can
        // reach a later group after a documented filter has changed.
        for (int q=0;q<outreach_quarters;++q) {
            for (auto pos=boundary(q);pos<boundary(q+1);++pos) {
                const auto& entry=run.ranks[pos];
                if (entry.status!=Status::not_sent || !available(entry.listing) ||
                    !can_notify_pair(run,entry) || offer_filter_bypass_reason(index,entry)) continue;
                const int center=candidate(entry.listing).center;
                eligible_centers[pos-anchor]=center;
                auto& program=coverage[center];
                if (program.counts[q]++==0) {
                    program.first[q]=pos;
                    if (std::none_of(program.counts.begin(),program.counts.begin()+q,[](int count){return count>0;}))
                        available_programs.push_back(center);
                }
            }
        }
        const auto start_program=[&](int center,int q) {
            auto& program=coverage[center];
            program.starts_in=q;
            ++started;
            pick(program.first[q],center,q);
            for (int later=q;later<outreach_quarters;++later) capacity[later]+=program.counts[later];
        };
        // Reserve each quarter's new program slots before handing out the
        // remaining candidate slots. Favor programs with eligible candidates
        // in quarters where the current programs cannot fill the drawn counts.
        if (available_programs.empty()) return selected;
        start_program(eligible_centers.front(),0);
        for (int q=0;q<outreach_quarters;++q) {
            for (int need=range.program_positions[q]-(q==0);need>0;--need) {
                int best=-1;
                int best_coverage=-1;
                for (int center:available_programs) {
                    const auto& program=coverage[center];
                    if (!program.counts[q] || program.starts_in>=0) continue;
                    int improvement=0;
                    for (int later=q;later<outreach_quarters;++later)
                        improvement+=std::min(program.counts[later],
                            std::max(0,range.candidate_positions[later]-capacity[later]));
                    if (improvement>best_coverage ||
                        (improvement==best_coverage && program.first[q]<coverage[best].first[q])) {
                        best=center;
                        best_coverage=improvement;
                    }
                }
                if (best<0) break;
                start_program(best,q);
            }
        }
        for (int q=0;q<outreach_quarters;++q) {
            for (auto pos=boundary(q);pos<boundary(q+1) &&
                 started<static_cast<std::size_t>(range.programs);++pos) {
                const int center=eligible_centers[pos-anchor];
                if (center>=0 && coverage[center].starts_in<0) start_program(center,q);
            }
        }
        const auto fill_candidates=[&](int q,int target) {
            for (auto pos=boundary(q);pos<boundary(q+1) && counts[q]<target &&
                 selected.size()<static_cast<std::size_t>(range.candidates);++pos) {
                const int center=eligible_centers[pos-anchor];
                if (center<0 || picked[pos-anchor]) continue;
                const int start=coverage[center].starts_in;
                if (start>=0 && start<=q) pick(pos,center,q);
            }
        };
        for (int q=0;q<outreach_quarters;++q) fill_candidates(q,range.candidate_positions[q]);
        for (int q=0;q<outreach_quarters && selected.size()<static_cast<std::size_t>(range.candidates);++q)
            fill_candidates(q,range.candidates);
        std::sort(selected.begin(),selected.end());
        if (schedule.outreach_program_intervals) {
            keep_program_intervals(run,range,selected,counts,eligible_centers);
            std::sort(selected.begin(),selected.end());
        }
        return selected;
    }

    void record_original_offer_event(std::ofstream& stream,int index,const Offer& offer,const char* event) {
        if (!stream.is_open() || offer.dual || offer.combined!=CompanionOrgan::none) return;
        const auto& allocation=allocations[index];
        if (allocation.restored || allocation.source_donor>=0 || allocation.en_bloc || allocation.rescue) return;
        stream << policy.name << ',' << index << ',' << offer.rank << ',' << event << ',' << now << '\n';
    }

    void notify_rank(int index,int position) {
        auto& run=allocations[index];
        auto& entry=run.ranks[position];
        if ((out.notice_progress.is_open() || schedule.remaining_kidney_confirmation) &&
            !run.restored && run.source_donor<0 && sides(index)==3 &&
            entry.combined==CompanionOrgan::none && !entry.first_notice_order) {
            int phase=run.first_acceptance_at>=0;
            entry.first_notice_order=1+phase;
            ++run.notice_count[phase];
            run.deepest_notice[phase]=std::max(run.deepest_notice[phase],entry.rank);
        }
        stage(run,entry,Status::awaiting);
        record_original_offer_event(out.initial_responses,index,entry,"notice");
        record_rank_reach(index,entry,RankReach::noticed);
        log(index,entry,"electronic_notice");
        mark_entrant(index,entry.listing,EntrantProgress::noticed);
        if (!entrant_progress.empty() && entrant_progress[person(entry.listing)] && run.source_donor<0 && !run.restored)
            ++entrant_rank_coverage[entrant_rank_band(entry.rank)][1];
    }

    void trace_initial_contact(int index,int contact_index,bool started) {
        if (!out.initial_contacts.is_open()) return;
        const auto& run=allocations[index];
        if (run.restored || run.source_donor>=0 || run.en_bloc || run.rescue) return;
        const auto& contact=run.contacts[contact_index];
        const auto emit=[&](int rank,const char* event) {
            out.initial_contacts << policy.name << ',' << index << ',' << contact_index << ',' << contact.center
                << ',' << now << ',' << rank << ',' << contact.rows.size() << ',' << contact.deadline << ',' << event << '\n';
        };
        if (started) {
            emit(0,"review_started");
        } else {
            for (int position:contact.rows) {
                const auto& offer=run.ranks[position];
                if (!offer.dual && offer.combined==CompanionOrgan::none) emit(offer.rank,"notice");
            }
        }
    }

    void send_notice(int index,int center,std::vector<int> rows) {
        auto& run=allocations[index];
        ++run.program_notices;
        int contact=static_cast<int>(run.contacts.size());
        run.centers.insert(center);
        if (schedule.timed_program_clearance>0 && rows.size()>1 && !run.restored && run.source_donor<0 &&
            !run.rescue && !run.en_bloc && !schedule.out_of_sequence && !schedule.program_proxy_by_rank &&
            !schedule.clinical.applies(DecisionStage::program,center) && schedule.timed_program_clearance<run.expiry-now)
            add(now+schedule.timed_program_clearance,Kind::timed_program_clearance,index,contact);
        Time deadline=std::min(now+hour,run.expiry);
        run.contacts.push_back({center,deadline,std::move(rows),now});
        trace_initial_contact(index,contact,false);
        add(deadline,Kind::initial_deadline,index,contact);
        programs[center].queue.emplace_back(index,contact);
        dispatch_program_work(center);
    }

    bool handle_single_priority_notice(int index,int position) {
        const auto& window=schedule.priority_notice_window;
        using Mode=Schedule::PriorityNoticeWindow::Mode;
        if (!window || (window->mode!=Mode::single && window->mode!=Mode::missing)) return false;
        auto& run=allocations[index];
        auto& row=run.ranks[position];
        const bool missing=window->mode==Mode::missing;
        if (!run.waves || run.restored || run.source_donor>=0 || run.en_bloc || run.release_fixed ||
            run.release_at<=now || row.dual || row.combined!=CompanionOrgan::none) return false;
        if (missing && row.rank>=run.deepest_ordinary_notice) return false;

        const Time clamp=schedule.arrivals[index].clamp;
        const bool grouped=missing && window->candidate_cap>1;
        // Preserve the first post-clamp wave and the next planned appointment.
        if (grouped && (run.edition!=0 || run.last_notice_wave_at<clamp)) return false;
        const Time previous=std::max(run.last_notice_wave_at,run.last_single_notice_at);
        const Time due=std::max({now,clamp+window->start_cold,previous+window->spacing});
        if (due>=std::min({run.release_at,run.expiry,clamp+window->end_cold})) return !missing;
        if (due>now) {
            if (run.priority_notice_wake!=due) {
                run.priority_notice_wake=due;
                add(due,Kind::priority_notice_wake,index);
            }
            return true;
        }
        if (bypass_offer_filter(index,row)) return true;

        // This contact uses ordinary intake without moving the planned wave.
        const int center=candidate(row.listing).center;
        run.last_single_notice_at=now;
        ++run.noticed;
        record_original_offer_event(out.initial_responses,index,row,missing ? "priority_missing_notice" : "priority_single_notice");
        notify_rank(index,position);
        std::vector<int> contact{position};
        if (grouped) {
            const auto cap=static_cast<std::size_t>(window->candidate_cap);
            for (auto pos=static_cast<std::size_t>(position)+1;pos<run.ranks.size() && contact.size()<cap;++pos) {
                const auto& entry=run.ranks[pos];
                if (!entry.dual && entry.combined==CompanionOrgan::none && entry.rank>=run.deepest_ordinary_notice) break;
                if (entry.status!=Status::not_sent || entry.dual || entry.combined!=CompanionOrgan::none ||
                    !available(entry.listing) || person_has_primary(index,entry.listing) ||
                    candidate(entry.listing).center!=center || !available_kidney_mask(run,entry) ||
                    offer_filter_bypass_reason(index,entry)) continue;
                contact.push_back(static_cast<int>(pos));
                ++run.noticed;
                record_original_offer_event(out.initial_responses,index,entry,"priority_grouped_missing_notice_member");
                notify_rank(index,static_cast<int>(pos));
            }
        }
        send_notice(index,center,std::move(contact));
        return true;
    }

    bool eligible_for_out_of_sequence(int index,const Offer& row) const {
        const auto& run=allocations[index];
        return !row.dual && row.combined==CompanionOrgan::none && available(row.listing) &&
            (!row.refused_sides || free_for_recipient(run,row,0) || free_for_recipient(run,row,1)) &&
            !person_has_primary(index,row.listing) && !offer_filter_bypass_reason(index,row);
    }

    bool try_out_of_sequence(int index) {
        auto& run=allocations[index];
        if (run.combined_blocks_kidney || run.sides_waiting_for_candidate_updates || !run.waves ||
            !primary_capacity(index) || !schedule.out_of_sequence || now>=run.expiry) return false;
        const auto& scenario=*schedule.out_of_sequence;
        if (run.out_of_sequence_attempts>=scenario.maximum_attempts) return true;
        constexpr std::array<double,5> distance_edges{50,150,250,500,1000};
        const int opo=donor(index).opo;
        int first_person=-1, target=-1, count=0;
        bool distinct_people_ahead=false;
        struct TargetBucket { int position=-1, candidates=0; double weight=0; };
        std::array<std::array<TargetBucket,2>,targeted_rank_limits.size()+1> buckets{};
        for (auto pos=run.front;pos<run.ranks.size();++pos) {
            const auto& row=run.ranks[pos];
            // An accepted companion offer can precede the kidney-alone list in storage.
            if (row.rank>scenario.maximum_rank) break;
            if (!can_reach_primary(row.status) || !eligible_for_out_of_sequence(index,row)) continue;
            const int recipient=person(row.listing);
            if (first_person<0) {
                first_person=recipient;
                continue;
            }
            distinct_people_ahead|=recipient!=first_person;
            if (!distinct_people_ahead || row.rank<scenario.minimum_rank || row.targeted_attempt ||
                (row.status!=Status::not_sent && row.status!=Status::provisional)) continue;
            if (!scenario.rank_weights && mix(allocation_key(index,row.rank,272)) % ++count==0)
                target=static_cast<int>(pos);
            if (scenario.distance_weights || scenario.rank_weights) {
                const auto rank_band=scenario.rank_weights && row.rank>=501 && row.rank<=targeted_rank_limits.back()
                    ? 1+(std::lower_bound(targeted_rank_limits.begin(),targeted_rank_limits.end(),row.rank)
                         -targeted_rank_limits.begin()) : 0;
                double weight=1.;
                if (scenario.distance_weights) {
                    const auto band=std::lower_bound(distance_edges.begin(),distance_edges.end(),row.distance)-distance_edges.begin();
                    const auto program=scenario.program_weights.find({opo,candidate(row.listing).center});
                    weight=(*scenario.distance_weights)[band] *
                        (program==scenario.program_weights.end() ? 1. : program->second);
                }
                auto& bucket=buckets[rank_band][row.distance>250];
                ++bucket.candidates;
                bucket.weight+=weight;
                if (draw(allocation_key(index,row.rank,274))*bucket.weight<weight)
                    bucket.position=static_cast<int>(pos);
            }
        }
        if (scenario.rank_weights) {
            // Use the configured mix among populated bands. Use candidate counts
            // to retain the share outside the fitted rank range and the geographic split within each band.
            std::array<int,targeted_rank_limits.size()+1> counts{};
            int within_range=0;
            double available_weight=0.;
            for (std::size_t band=0;band<buckets.size();++band) {
                counts[band]=buckets[band][0].candidates+buckets[band][1].candidates;
                if (band && counts[band]) {
                    within_range+=counts[band];
                    available_weight+=(*scenario.rank_weights)[band-1];
                }
            }
            double cumulative=0.;
            for (std::size_t band=0;band<buckets.size();++band) {
                if (!counts[band]) continue;
                const double weight_per_candidate=band ?
                    ((*scenario.rank_weights)[band-1]/available_weight)*within_range/counts[band] : 1.;
                for (std::size_t zone=0;zone<2;++zone) {
                    const auto& bucket=buckets[band][zone];
                    if (!bucket.candidates) continue;
                    const double weight=weight_per_candidate*bucket.candidates;
                    cumulative+=weight;
                    if (draw(allocation_key(index,run.out_of_sequence_attempts,285+2*band+zone))*cumulative<weight)
                        target=bucket.position;
                }
            }
        } else if (target>=0 && scenario.distance_weights) {
            target=buckets[0][run.ranks[target].distance>250].position;
        }
        if (target<0) return true;
        run.out_of_sequence_target=target;
        auto& row=run.ranks[target];
        row.targeted_attempt=++run.out_of_sequence_attempts;
        log_out_of_sequence(index,row,"selected");
        if (row.status==Status::not_sent && !scenario.primary_without_initial_review) {
            notify_rank(index,target);
            ++run.noticed;
            send_notice(index,candidate(row.listing).center,{target});
            log_out_of_sequence(index,row,"targeted_notice");
        }
        return true;
    }

    void retry_out_of_sequence(int index) {
        const auto& run=allocations[index];
        const auto& scenario=*schedule.out_of_sequence;
        if (run.out_of_sequence_attempts<scenario.maximum_attempts && scenario.retry_after<run.expiry-now)
            add(now+scenario.retry_after,Kind::out_of_sequence_review,index);
    }

    void release(int index,bool early=false) {
        auto& run=allocations[index];
        const Time wave_clock=early || run.release_anchor<0 ? now : run.release_anchor;
        if (wave_clock==now && (run.combined_blocks_kidney || run.sides_waiting_for_candidate_updates)) return;
        if (!early) {
            run.release_at=-1;
            run.release_fixed=false;
            run.release_anchor=-1;
        }
        if (run.combined_blocks_kidney || run.sides_waiting_for_candidate_updates) {
            reschedule(index,wave_clock);
            return;
        }
        int open=open_offer_units(run);
        bool priority_needs_notice=false;
        // A provisional backup cannot take the place of the next eligible
        // rank while that rank is still waiting for its first notice.
        if (limits_provisional_interest() && primary_capacity(index)) {
            for (auto pos=run.front;pos<run.ranks.size();++pos) {
                const auto& row=run.ranks[pos];
                if (!can_reach_primary(row.status) || !available(row.listing) || !can_notify_pair(run,row) ||
                    person_has_primary(index,row.listing))
                    continue;
                priority_needs_notice=row.status==Status::not_sent;
                break;
            }
        }
        // The first follow-up is drawn from all historical opening waves,
        // including allocations that continued while programs were interested.
        bool first_followup=schedule.outreach_sequence && run.waves==1 && !run.restored;
        priority_needs_notice=priority_needs_notice || first_followup;
        if (open==0 || (!early && !priority_needs_notice && limits_provisional_interest() &&
                        enough_interested_candidates(run,open))) {
            if (wave_clock>now) reschedule(index,wave_clock);
            return;
        }
        std::map<int,std::vector<int>> group;
        int wave_number=run.waves+run.restored;
        int budget=wave_number==0 ? policy.first_centers : policy.later_centers;
        int candidate_limit=policy.wave_max;
        int rank_span=0;
        const OutreachRange* positioned=nullptr;
        Time gap=policy.cadence;
        if (early) {
            budget=policy.early_opening->programs;
            candidate_limit=policy.early_opening->candidates;
        } else if (!schedule.outreach.empty()) {
            int phase=wave_number==0 ? 0 : 1+(wave_clock-run.opened_at>=late_outreach_wave);
            int cell=donor(index).dcd*outreach_phases+phase;
            const auto& wave=schedule.outreach[cell];
            auto draw_key=mix(allocation_key(index,wave_number,184));
            auto draw_position=draw_key%samples;
            budget=wave.programs[draw_position];
            const auto gap_position=mix(allocation_key(index,wave_number,185))%samples;
            const bool after_clamp=wave_clock>=schedule.arrivals[donor_id(index)].clamp;
            gap=schedule.outreach_clamp_gaps.empty() ? wave.next_gap[gap_position] :
                schedule.outreach_clamp_gaps[cell][gap_position][after_clamp];
            if (!schedule.outreach_ranges.empty()) {
                const auto& range=outreach_range(index,cell,draw_key);
                budget=range.programs;
                candidate_limit=range.candidates;
                rank_span=range.rank_span;
                if ((schedule.outreach_all_positions || rank_span>=positioned_outreach_min_span) &&
                    range.program_positions[0]) positioned=&range;
            }
        }
        int offered=0;
        std::size_t range_end=run.ranks.size();
        auto notify_candidate=[&](std::size_t pos, int center) {
            const auto& row=run.ranks[pos];
            if (!early && !row.dual && row.combined==CompanionOrgan::none)
                run.deepest_ordinary_notice=std::max(run.deepest_ordinary_notice,row.rank);
            group[center].push_back(static_cast<int>(pos));
            ++offered;
            notify_rank(index,static_cast<int>(pos));
        };
        if (positioned) {
            skip_closed_notice_prefix(index);
            for (auto [pos,center]:positioned_notice(index,*positioned)) notify_candidate(pos,center);
            while (run.cursor<run.ranks.size() && run.ranks[run.cursor].status!=Status::not_sent)
                ++run.cursor;
        } else {
            while (run.cursor<range_end && offered<candidate_limit) {
                auto& entry=run.ranks[run.cursor];
                if (entry.status!=Status::not_sent) {
                    ++run.cursor;
                    continue;
                }
                if (!can_notify_pair(run,entry)) {
                    bypass_dual(index,entry);
                    ++run.cursor;
                    continue;
                }
                if (!available(entry.listing)) {
                    if (registrations[entry.listing].active)
                        defer_until_hold_ends(index,static_cast<int>(run.cursor));
                    else stage(run,entry,Status::no);
                    ++run.cursor;
                    continue;
                }
                int center=candidate(entry.listing).center;
                const bool can_contact_program=group.size()<static_cast<std::size_t>(budget) || group.contains(center);
                // A fixed bypass uses no program slot. Check documented
                // rules only when this wave can contact the program.
                if (bypass_offer_filter(index,entry,can_contact_program)) {
                    ++run.cursor;
                    continue;
                }
                if (!can_contact_program) break;
                if (!offered && rank_span) range_end=std::min(range_end,run.cursor+rank_span);
                notify_candidate(run.cursor++,center);
            }
            if (rank_span) {
                // Keep the cursor on the first unsent rank. Later notices and
                // primary offers still progress through the original match order.
                for (auto pos=run.cursor;pos<range_end && offered<candidate_limit;++pos) {
                    auto& entry=run.ranks[pos];
                    if (entry.status!=Status::not_sent || !available(entry.listing) || !can_notify_pair(run,entry)) continue;
                    int center=candidate(entry.listing).center;
                    if (group.contains(center) && !bypass_offer_filter(index,entry)) notify_candidate(pos,center);
                }
            }
        }
        if (offered) {
            ++run.waves;
            run.last_notice_wave_at=now;
            run.noticed+=offered;
            for (auto& [center,rows]:group) send_notice(index,center,std::move(rows));
        }
        if (early) {
            const Time clamp=schedule.arrivals[donor_id(index)].clamp;
            out.early_opening << policy.name << ',' << donor_id(index) << ',' << now << ',' << now-clamp
                << ',' << open << ',' << group.size() << ',' << offered << '\n';
        } else if (schedule.outreach_continuation.empty()) {
            reschedule(index,wave_clock+gap);
        } else if (offered) {
            Time elapsed=wave_clock-run.opened_at;
            int phase=wave_number==0 ? 0 : 1+static_cast<int>(std::upper_bound(
                continuation_edges.begin(),continuation_edges.end(),elapsed)-continuation_edges.begin());
            int stages=continuation_groups;
            if (schedule.outreach_sequence) {
                int count=std::upper_bound(sequence_count_edges.begin(),sequence_count_edges.end(),wave_number+1)
                    -sequence_count_edges.begin();
                int time=std::upper_bound(sequence_time_edges.begin(),sequence_time_edges.end(),elapsed)
                    -sequence_time_edges.begin();
                phase=count*sequence_time_groups+time;
                stages=sequence_groups;
            }
            int cell=(2*donor(index).dcd+(sides(index)==3))*stages+phase;
            const auto& continuation=schedule.outreach_continuation[cell];
            Time next_gap=continuation.gaps[mix(allocation_key(index,wave_number,185))%samples];
            if (elapsed+next_gap<continuation_window && draw(allocation_key(index,wave_number,186))<continuation.probability)
                reschedule(index,wave_clock+next_gap);
        }
        advance(index);
    }
    const OutreachRange& outreach_range(int index,int cell,std::uint64_t draw_key) const {
        if (schedule.outreach_empirical.empty()) return schedule.outreach_ranges[cell][draw_key%samples];
        auto origin=cell*outreach_age_cells;
        double months=donor(index).age_months;
        int age=months>=0 ? 1+static_cast<int>(std::lower_bound(outreach_age_months.begin(),outreach_age_months.end(),months)
                                              -outreach_age_months.begin()) : 0;
        const auto& selected=schedule.outreach_empirical[origin+age];
        const auto& waves=selected.empty() ? schedule.outreach_empirical[origin] : selected;
        return waves[draw_key%waves.size()];
    }
    double initial_notice_rank_factor(int index,const Offer& offer,Time noticed_at) const {
        const auto& run=allocations[index];
        if (schedule.initial_rank_odds.empty() || run.restored || run.source_donor>=0 || run.en_bloc ||
            offer.dual || offer.combined!=CompanionOrgan::none) return 1.;
        const auto factor=std::ranges::lower_bound(schedule.initial_rank_odds,offer.rank,{},
                                                   &Schedule::InitialRankOdds::maximum_rank);
        return noticed_at<schedule.arrivals[index].clamp ? factor->pre_clamp : factor->post_clamp;
    }

    double center_interest_factor(int center) const {
        const auto effect=schedule.center_interest_odds.find(center);
        return effect==schedule.center_interest_odds.end() ? 1. : effect->second;
    }

    double initial_interest_probability(int index,const Offer& offer,Time noticed_at,double center_multiplier) const {
        const double chance=data.probability(donor(index),offer.rank,offer.distance).provisional;
        return odds(chance,center_multiplier*allocations[index].donor_interest_odds*initial_notice_rank_factor(index,offer,noticed_at));
    }

    bool shared_team_available(int center) const {
        return !schedule.shared_program_teams ||
            programs[center].teams < schedule.primary_program_teams-primary_programs[center].active;
    }

    void dispatch_program_work(int center,bool primary=false) {
        if (primary || schedule.shared_program_teams) dispatch_primary_reviews(center);
        if (!primary || schedule.shared_program_teams) review(center);
    }

    void review(int center) {
        auto& program=programs[center];
        const double center_multiplier=center_interest_factor(center);
        while (program.teams<policy.teams && !program.queue.empty() && shared_team_available(center)) {
            auto [run,position,rescue_wave]=program.queue.front();
            program.queue.pop_front();
            auto& a=allocations[run];
            if (rescue_wave) {
                start_rescue_review(run,position,rescue_wave,center);
                continue;
            }
            if (a.finished || a.contacts[position].deadline<=now) continue;
            auto& c=a.contacts[position];
            if (std::none_of(c.rows.begin(),c.rows.end(),[&](int j){
                return a.ranks[j].status==Status::awaiting && registrations[a.ranks[j].listing].active;
            })) continue;
            trace_initial_contact(run,position,true);
            ++program.teams;
            add(now+policy.review,Kind::team_available,center);
            auto random=allocation_key(run,a.ranks[c.rows.front()].listing,100);
            double range=std::min(1.,data.range_rate*policy.program_range_scale);
            if (schedule.program_ranges.active() && c.rows.size()>1) {
                std::vector<int> eligible;
                for (int j:c.rows) {
                    const auto& o=a.ranks[j];
                    if (o.status==Status::awaiting && registrations[o.listing].active) eligible.push_back(j);
                }
                if (eligible.size()>1) {
                    const auto& group=range_group(run,c,static_cast<int>(eligible.size()));
                    if (draw(random)<range_chance(group)) {
                        auto sampled=mix(allocation_key(run,a.ranks[c.rows.front()].listing,188))%samples;
                        for (int k:group.patterns[sampled].positions(static_cast<int>(eligible.size())))
                            c.range_rows.push_back(eligible[k]);
                        Time response=initial_response_time(c,a.ranks[c.range_rows.front()].rank,false,random+1);
                        if (response<=c.deadline) add(response,Kind::range_reply,run,position);
                    }
                }
            } else if (c.rows.size()>1 && draw(random)<range) {
                Time response=initial_response_time(c,a.ranks[c.rows.front()].rank,false,random+1);
                if (response<=c.deadline) add(response,Kind::range_reply,run,position);
                continue;
            }
            const bool group_initial=c.rows.size()>1 && !a.restored && a.source_donor<0 && !a.en_bloc;
            const bool group_clock=group_initial && schedule.group_initial_reply_clock;
            const bool group_interest=group_initial && schedule.group_initial_interest_draw;
            const double shared_interest=group_interest ?
                draw(allocation_key(run,a.ranks[c.rows.front()].listing,290)) : 0.;
            std::array<Time,2> grouped_reply_at{-1,-1};
            for (int j:c.rows) {
                auto& offer=a.ranks[j];
                if (offer.status!=Status::awaiting || !registrations[offer.listing].active ||
                    std::binary_search(c.range_rows.begin(),c.range_rows.end(),j)) continue;
                auto choice=offer_key(run,offer,101);
                const bool ordinary=!offer.dual && offer.combined==CompanionOrgan::none;
                const double willingness=group_interest && ordinary ? shared_interest : draw(choice);
                offer.interest=willingness<initial_interest_probability(run,offer,c.noticed_at,center_multiplier);
                auto& cached=grouped_reply_at[offer.interest];
                Time response=group_clock && ordinary && cached>=0 ? cached :
                    initial_response_time(c,offer.rank,offer.interest,choice+1);
                if (group_clock && ordinary) cached=response;
                if (response<=c.deadline) add(response,Kind::initial_reply,run,j);
            }
        }
    }

    int extend_range_refusal(int index,int contact_id,int closed) {
        auto& run=allocations[index];
        if (!schedule.range_refusal_reach || run.restored || run.source_donor>=0 || closed<2) return 0;
        const auto& contact=run.contacts[contact_id];
        const int last=*std::max_element(contact.rows.begin(),contact.rows.end());
        const auto group=std::lower_bound(range_reach_size_limits.begin(),range_reach_size_limits.end(),closed)
            -range_reach_size_limits.begin();
        const auto draw_key=mix(allocation_key(index,run.ranks[contact.rows.front()].listing,273));
        const int requested=(*schedule.range_refusal_reach)[group][draw_key%samples];
        int extended=0, last_closed=0;
        for (std::size_t pos=static_cast<std::size_t>(last)+1;pos<run.ranks.size() && extended<requested;++pos) {
            auto& offer=run.ranks[pos];
            if (offer.status!=Status::not_sent || offer.dual || offer.combined!=CompanionOrgan::none ||
                !registrations[offer.listing].active || candidate(offer.listing).center!=contact.center) continue;
            stage(run,offer,Status::no);
            ++extended;
            last_closed=offer.rank;
            log(index,offer,"range_refused_before_notice");
        }
        out.range_refusal_reach << policy.name << ',' << donor_id(index) << ',' << closed << ','
                                << requested << ',' << extended << ',' << last_closed << '\n';
        return extended;
    }

    void process_offer(const Event& event) {
        int i=event.owner, j=event.item;
        auto& a=allocations[i];
        const bool isolated_review=a.combined_candidates && !a.combined_blocks_kidney &&
            (event.kind==Kind::combined_program_reply || event.kind==Kind::combined_patient_reply ||
             event.kind==Kind::split_liver_handoff);
        if (a.finished && !isolated_review) return;
        if (now>a.expiry && event.kind!=Kind::post_acceptance_check && event.kind!=Kind::crossmatch_done) return;
        switch(event.kind) {
            case Kind::combined_open: order_combined_offers(i); next_combined_offer(i); break;
            case Kind::combined_program_reply: combined_reply(i,j,false); break;
            case Kind::combined_patient_reply: combined_reply(i,j,true); break;
            case Kind::split_liver_handoff: next_combined_offer(i); break;
            case Kind::reexecute_after_candidate_updates: rerun_after_candidate_updates(i); break;
            case Kind::organ_center_assistance:
                if (!a.organ_center_pending) break;
                a.organ_center_pending=false;
                a.organ_center_assisted=true;
                log(i,a.ranks[j],"organ_center_assistance_started");
                advance(i);
                break;
            case Kind::ready:
            case Kind::advance: advance(i); break;
            case Kind::backup_refill:
                if (a.release_at<0 && !enough_interested_candidates(a,open_offer_units(a)))
                    reschedule(i,now+policy.cadence);
                break;
            case Kind::priority_notice_wake:
                if (a.priority_notice_wake==now) {
                    a.priority_notice_wake=-1;
                    advance(i);
                }
                break;
            case Kind::out_of_sequence_review:
                a.out_of_sequence_review_pending=!try_out_of_sequence(i) && schedule.out_of_sequence->review_when_available;
                if (a.out_of_sequence_target>=0) advance(i);
                break;
            case Kind::expire: expire(i); break;
            case Kind::rescue_program_reply: rescue_program_reply(i,j); break;
            case Kind::rescue_patient_reply: rescue_patient_reply(i,j); break;
            case Kind::rescue_settle:
                if (a.rescue && a.rescue->waves==j && !a.rescue->replies.empty())
                    settle_rescue_wave(i);
                break;
            case Kind::ranked_batch_settle:
                if (a.ranked_batch && a.ranked_batch->settle_at==now) settle_ranked_batch(i);
                break;
            case Kind::release:
                if (j==a.release_token) release(i);
                break;
            case Kind::clamp_outreach_update: update_pending_notice_at_clamp(i); break;
            case Kind::initial_deadline:
            case Kind::range_reply: {
                int closed=0;
                const auto& contact=a.contacts[j];
                const auto& rows=event.kind==Kind::range_reply && !contact.range_rows.empty() ? contact.range_rows : contact.rows;
                for (int row:rows) {
                    auto& o=a.ranks[row];
                    if (o.status!=Status::awaiting) continue;
                    o.initial_refused=event.kind==Kind::range_reply && registrations[o.listing].active;
                    if (o.initial_refused) record_original_offer_event(out.initial_responses,i,o,"no");
                    stage(a,o,Status::no);
                    log(i,o,event.kind==Kind::range_reply ? "range_refused" : "initial_deadline");
                    ++closed;
                }
                if (event.kind==Kind::range_reply && closed) {
                    ++a.range_actions;
                    a.range_rows+=closed+extend_range_refusal(i,j,closed);
                } else a.expired_initial+=closed;
                add(now,Kind::advance,i);
                break;
            }
            case Kind::initial_reply: {
                auto& o=a.ranks[j];
                if (o.status!=Status::awaiting) break;
                if (!can_notify_pair(a,o)) {
                    bypass_dual(i,o);
                    add(now,Kind::advance,i);
                    break;
                }
                const bool active=registrations[o.listing].active;
                bool yes=o.interest && active;
                o.initial_refused=!o.interest && active;
                if (active) record_original_offer_event(out.initial_responses,i,o,yes ? "yes" : "no");
                stage(a,o,yes ? Status::provisional : Status::no);
                log(i,o,yes ? "provisional_yes" : "candidate_declined_at_review");
                if (yes) {
                    record_rank_reach(i,o,RankReach::interested);
                    if (!reuse_program_refusal(i,j)) {
                        Time delay=withdrawals.delay(draw(offer_key(i,o,112)),policy.withdraw_scale);
                        if (delay>0 && now+delay<a.expiry)
                            add(now+delay,Kind::backup_withdrawal,i,j);
                    }
                }
                add(now,Kind::advance,i);
                break;
            }
            case Kind::backup_withdrawal: withdraw_backup(i,j); break;
            case Kind::timed_program_clearance: clear_program_contact(i,j); break;
            case Kind::primary_review_start:
                if (auto* review=find_primary(a,j);review && review->start_review_at==now) {
                    review->start_review_at=-1;
                    dispatch_or_begin_primary(i,j,*review,true);
                }
                break;
            case Kind::primary_reply: program_reply(i,j); break;
            case Kind::patient_reply: patient_reply(i,j); break;
            case Kind::resume_acceptance:
                if (int side=primary_side(a,j);side>=0) accept_patient(i,j,side);
                break;
            case Kind::primary_deadline:
                if (auto* review=find_primary(a,j);review && review->deadline==now) {
                    ++a.expired_primary;
                    auto outcome=review->patient_reached ? PrimaryOutcome::patient_deadline : PrimaryOutcome::program_deadline;
                    decline(i,j,*review,outcome,"primary_deadline");
                }
                break;
            case Kind::post_acceptance_check: check_accepted_kidney(i,j); break;
            case Kind::crossmatch_done: finalize(i,j); break;
            default: throw std::logic_error("Unexpected offer event");
        }
    }

    void withdraw_backup(int index,int j) {
        auto& a=allocations[index];
        auto& backup=a.ranks[j];
        if (backup.status!=Status::provisional || !available(backup.listing)) return;
        int slots=open_offer_units(a);
        std::array<int,2> people_ahead{-1,-1};
        int ahead=0;
        for (std::size_t i=a.front; i<static_cast<std::size_t>(j) && ahead<slots; ++i) {
            const auto& o=a.ranks[i];
            int p=person(o.listing);
            if (o.status==Status::no || p==person(backup.listing) || p==people_ahead[0] ||
                !available(o.listing)) continue;
            people_ahead[ahead++]=p;
        }
        // This optional estimate describes provisional entries with earlier
        // candidates still in consideration. It is not a Policy 5.4.D offer.
        if (ahead<slots) return;
        stage(a,backup,Status::no,ProvisionalClosure::withdrawal);
        ++a.withdrawn_backups;
        log(index,backup,"backup_withdrawn");
        add(now,Kind::advance,index);
        request_backup_refill(index);
    }

    bool rescue_provisional(int index,Offer& row) {
        auto& run=allocations[index];
        if (row.status==Status::not_sent) {
            const auto& c=candidate(row.listing);
            auto effect=schedule.center_interest_odds.find(c.center);
            double multiplier=run.donor_interest_odds*(effect==schedule.center_interest_odds.end() ? 1 : effect->second);
            const auto p=data.probability(donor(index),row.rank,row.distance).provisional;
            row.status=draw(offer_key(index,row,101))<odds(p,multiplier) ? Status::provisional : Status::no;
        }
        if (row.status!=Status::provisional || !available(row.listing) || !can_notify_pair(run,row)) return false;
        const Time withdrawal=withdrawals.delay(draw(offer_key(index,row,112)),policy.withdraw_scale);
        if (withdrawal>0 && run.opened_at+withdrawal<=now) {
            row.status=Status::no;
            ++run.withdrawn_backups;
            return false;
        }
        if (const char* reason=offer_filter_bypass_reason(index,row)) {
            ++run.offer_filter_bypasses;
            row.status=Status::no;
            log(index,row,reason);
            return false;
        }
        return true;
    }

    Time rescue_contacts_spent=0;
    Time credits_earned=0;
    bool online_credits=false;
    Market* credit_consumer=nullptr;
    std::set<int> waiting_for_credits;

    void release_online_credits(Time at,int contacts) {
        credits_earned+=contacts;
        for (int index:waiting_for_credits) add(at,Kind::advance,index);
        waiting_for_credits.clear();
    }

    void advance_rescue(int index) {
        auto& run=allocations[index];
        auto& state=*run.rescue;
        if (!state.replies.empty() || now>=run.expiry || now<run.ready || !open_offer_units(run)) return;
        if (state.exhausted) {
            if (!num(run,Slot::held)) expire(index);
            return;
        }
        auto next=[&] {
            while (run.cursor<run.ranks.size() && !rescue_provisional(index,run.ranks[run.cursor]))
                ++run.cursor;
            return run.cursor<run.ranks.size();
        };
        if (state.work_queued>=state.contact_budget || !next()) {
            state.exhausted=true;
            if (!num(run,Slot::held)) expire(index);
            return;
        }
        if (state.tail_maximum_primary>=0 && num(run,Slot::held)==0) {
            const double cold_odds=save_cold_odds(donor(index).kdpi,now,schedule.arrivals[donor_id(index)].clamp);
            const double bound=rescue_tail_acceptance_upper(run.ranks.size()-run.cursor,state.tail_maximum_primary,
                policy.primary_odds*cold_odds,num(run,Slot::open));
            if (bound<=rescue_tail_expected_loss_limit) {
                state.tail_bound=bound;
                expire(index);
                return;
            }
        }
        const int first=run.ranks[run.cursor].rank;
        const bool save=state.save.batch && first>=state.save.rank;
        const bool routed=state.routed && now-run.ready>=hour && state.initial_reviews>=2 &&
            state.rescue_contacts<48;
        const bool center_batch=state.fixed_centers && state.waves>0;
        const bool rescue=save || routed || center_batch;
        const bool opening=state.waves==0 && !rescue;
        const int limit=save ? state.save.batch : routed ? 24 : center_batch ? 400 : opening ? 2 : 1;
        const int policy_centers=routed ? std::min(10,48-state.rescue_contacts) : center_batch ? state.fixed_centers : limit;
        int center_limit=std::min(policy_centers,state.contact_budget-state.work_queued);
        if (online_credits) {
            const Time available=credits_earned-rescue_contacts_spent;
            if (available==0) {
                waiting_for_credits.insert(index);
                return;
            }
            center_limit=static_cast<int>(std::min<Time>(center_limit,available));
        } else if (!schedule.rescue_credits.empty()) {
            // Credits are released by the independent SAVE Y=1 reference market.
            const auto next_credit=std::ranges::upper_bound(schedule.rescue_credits,now,{},
                &std::pair<Time,Time>::first);
            const Time released=next_credit==schedule.rescue_credits.begin() ? 0 : std::prev(next_credit)->second;
            const Time remaining=released-rescue_contacts_spent;
            if (remaining==0) {
                if (next_credit!=schedule.rescue_credits.end() && next_credit->first<run.expiry)
                    add(next_credit->first,Kind::advance,index);
                return;
            }
            center_limit=static_cast<int>(std::min<Time>(center_limit,remaining));
        }
        const bool extend=save && state.reuse_centers;
        state.early=routed || center_batch || (save && state.early_save);
        state.opened=now;
        state.deadline=std::min(run.expiry,now+(rescue || opening ? 30*60 : 15*60));
        state.next_reply=0;
        std::map<int,int> centers;
        while ((extend || static_cast<int>(state.replies.size())<limit) && next()) {
            auto& row=run.ranks[run.cursor];
            if (opening && state.save.batch && !state.replies.empty() && row.rank>=state.save.rank) break;
            const int center=candidate(row.listing).center;
            if (static_cast<int>(state.replies.size())>=limit && !centers.contains(center)) break;
            if (!centers.contains(center)) {
                if (static_cast<int>(centers.size())==center_limit) break;
                centers.emplace(center,static_cast<int>(state.jobs.size()));
                state.jobs.emplace_back();
            }
            auto& job=state.jobs[centers.at(center)];
            if (routed && job.size()>=4) break;
            job.push_back(static_cast<int>(state.replies.size()));
            state.replies.push_back({static_cast<int>(run.cursor++)});
            row.status=Status::primary;
        }
        ++state.waves;
        ++run.waves;
        const int reviews=static_cast<int>(state.replies.size());
        const int contacts=static_cast<int>(centers.size());
        if (!rescue) state.initial_reviews+=reviews;
        if (rescue) {
            if (state.first_rescue<0) {
                state.first_rescue=now;
                state.first_rank=first;
            }
            state.rescue_contacts+=contacts;
            state.rescue_max_centers=std::max(state.rescue_max_centers,contacts);
            state.rescue_max_candidates=std::max(state.rescue_max_candidates,reviews);
            for (const auto& job:state.jobs)
                state.max_per_center=std::max(state.max_per_center,static_cast<int>(job.size()));
        }
        if (reviews==0) throw std::logic_error("Empty kidney rescue wave");
        // These contacts release final reviews for already-provisional rows.
        run.noticed+=reviews;
        run.program_notices+=contacts;
        run.primaries+=reviews;
        state.work_queued+=contacts;
        if (online_credits || !schedule.rescue_credits.empty()) rescue_contacts_spent+=contacts;
        if (credit_consumer) credit_consumer->release_online_credits(now,contacts);
        if (run.first_primary_at<0) run.first_primary_at=now;
        for (const auto& [center,job]:centers) {
            run.centers.insert(center);
            programs[center].queue.push_back({index,job,state.waves});
        }
        for (const auto& [center,job]:centers) dispatch_program_work(center);
        add(state.deadline,Kind::rescue_settle,index,state.waves);
    }

    void start_rescue_review(int index,int job,int wave,int center) {
        auto& run=allocations[index];
        auto& state=*run.rescue;
        if (run.finished || state.waves!=wave || state.replies.empty() || now>=state.deadline) return;
        ++programs[center].teams;
        ++state.work_started;
        state.queue_seconds+=now-state.opened;
        add(now+policy.review,Kind::team_available,center);
        for (int reply:state.jobs[job]) {
            const int position=state.replies[reply].position;
            auto& row=run.ranks[position];
            ++state.started_reviews;
            if (!available(row.listing)) {
                ++state.unavailable_at_reply;
                state.replies[reply].accept_mask=0;
                continue;
            }
            auto lag=primary_lag(index,row,false);
            if (lag && now+*lag<=state.deadline) add(now+*lag,Kind::rescue_program_reply,index,position);
        }
        if (state.early) add(now,Kind::rescue_settle,index,wave);
    }

    RescueReply* rescue_reply(int index,int position) {
        auto& replies=allocations[index].rescue->replies;
        auto where=std::ranges::lower_bound(replies,position,{},&RescueReply::position);
        return where!=replies.end() && where->position==position && where->accept_mask<0 ? &*where : nullptr;
    }

    void resolve_rescue_reply(int index,RescueReply& reply,int mask) {
        auto& state=*allocations[index].rescue;
        reply.accept_mask=mask;
        if (state.early) add(now,Kind::rescue_settle,index,state.waves);
    }

    int rescue_program_mask(int index,const Offer& row,double cold_odds=1.) {
        const auto& run=allocations[index];
        const auto& organ=donor(index);
        const auto* recorded=recorded_responses(index,row);
        const double chance=recorded ? recorded->proceeded : schedule.rescue_calibration ?
            schedule.rescue_calibration->probability(organ,row.distance,now-schedule.arrivals[donor_id(index)].clamp) :
            data.probability(organ,row.rank,row.distance).primary_yes;
        const double u=draw(offer_key(index,row,105));
        auto agrees=[&](int mask) {
            const double adjustment=policy.primary_odds*((run.difficult_sides&mask) ? policy.hard_odds : 1.)*cold_odds;
            return row.program_decision>=0 ? row.program_decision!=0 :
                chance==1 || (adjustment>0 && u<odds(chance,adjustment));
        };
        if (paired_offer(run,row)) return both_open(run) && agrees(3) && !row.refused_sides ? 3 : 0;
        int mask=0;
        for (int side=0;side<2;++side)
            if (free_for_recipient(run,row,side) && agrees(1<<side)) mask|=1<<side;
        return mask;
    }

    void rescue_program_reply(int index,int position) {
        auto* reply=rescue_reply(index,position);
        if (!reply) return;
        auto& run=allocations[index];
        auto& row=run.ranks[position];
        if (!available(row.listing)) ++run.rescue->unavailable_at_reply;
        if (schedule.rescue_calibration) {
            // The observed final decision includes patient acceptance. Resolve timeliness here
            // and draw that decision once at the policy's actual settlement time.
            resolve_rescue_reply(index,*reply,available(row.listing) ? 3 : 0);
            return;
        }
        if (!available(row.listing) || !rescue_program_mask(index,row)) {
            resolve_rescue_reply(index,*reply,0);
            return;
        }
        ++run.patients;
        ++run.actionable_offers;
        if (run.first_actionable_at<0) run.first_actionable_at=now;
        auto lag=primary_lag(index,row,true);
        if (lag && now+*lag<=run.rescue->deadline) add(now+*lag,Kind::rescue_patient_reply,index,position);
    }

    void rescue_patient_reply(int index,int position) {
        auto* reply=rescue_reply(index,position);
        if (!reply) return;
        const auto& row=allocations[index].ranks[position];
        const auto* recorded=recorded_responses(index,row);
        const double chance=recorded ? recorded->patient_acceptance.value_or(policy.patient_acceptance) : policy.patient_acceptance;
        const bool accepts=row.patient_decision>=0 ? row.patient_decision!=0 : draw(offer_key(index,row,107))<chance;
        if (!available(row.listing)) ++allocations[index].rescue->unavailable_at_reply;
        resolve_rescue_reply(index,*reply,accepts && available(row.listing) ? rescue_program_mask(index,row) : 0);
    }

    void settle_rescue_wave(int index) {
        auto& run=allocations[index];
        auto& state=*run.rescue;
        const bool deadline=now==state.deadline;
        if (!deadline && !state.early) return;
        while (state.next_reply<state.replies.size() && open_offer_units(run)) {
            auto& reply=state.replies[state.next_reply];
            if (reply.accept_mask<0 && !deadline) return;
            ++state.next_reply;
            auto& row=run.ranks[reply.position];
            if (reply.accept_mask<0) {
                ++state.missed_reviews;
                ++run.expired_primary;
            }
            if (reply.accept_mask<=0 || !available(row.listing) || !can_notify_pair(run,row)) {
                row.status=Status::no;
                continue;
            }
            const int available_sides=free_for_recipient(run,row,0) | (free_for_recipient(run,row,1)<<1);
            int mask=reply.accept_mask & available_sides;
            if (mask && schedule.rescue_calibration)
                mask &= rescue_program_mask(index,row);
            if (mask && schedule.save_cold_ischemia)
                mask &= rescue_program_mask(index,row,save_cold_odds(
                    donor(index).kdpi,now,schedule.arrivals[donor_id(index)].clamp));
            if (!mask) {
                row.status=Status::no;
                continue;
            }
            if (schedule.rescue_calibration) {
                ++run.patients;
                ++run.actionable_offers;
                if (run.first_actionable_at<0) run.first_actionable_at=now;
            }
            int side=mask==2 ? 1 : 0;
            if (mask==3 && !paired_offer(run,row)) {
                const int actor=row.opo_selects_side;
                double left=schedule.first_kidney_left[actor];
                if (!actor && !schedule.first_kidney_left_by_program.empty())
                    left=schedule.first_kidney_left_by_program[candidate(row.listing).center];
                side=draw(offer_key(index,row,215+actor))<left ? 0 : 1;
            }
            set_primary(run,side,reply.position,state.deadline);
            const bool pair=paired_offer(run,row);
            record_kidney_progress(index,side,KidneyProgress::actionable,pair);
            if (row.route==OfferRoute::national_assistance && !run.organ_center_assisted) {
                ++run.organ_center_requests;
                run.organ_center_assisted=true;
            }
            accept_patient(index,reply.position,side);
        }
        for (;state.next_reply<state.replies.size();++state.next_reply) {
            auto& row=run.ranks[state.replies[state.next_reply].position];
            row.status=Status::no;
        }
        state.replies.clear();
        state.jobs.clear();
        add(now,Kind::advance,index);
    }

    void trace_queue_wait(int index,std::string_view reason,int waiting_rank=0) {
        if (!out.ordinary_queue.is_open()) return;
        auto& run=allocations[index];
        const bool ranked=out.initial_contacts.is_open();
        if (run.restored || run.source_donor>=0 || run.en_bloc || run.rescue ||
            (run.traced_queue_wait==reason && (!ranked || run.traced_waiting_rank==waiting_rank))) return;
        run.traced_queue_wait=reason;
        run.traced_waiting_rank=waiting_rank;
        out.ordinary_queue << policy.name << ',' << index << ',' << now << ',' << reason;
        if (ranked) out.ordinary_queue << ',' << waiting_rank;
        out.ordinary_queue << '\n';
    }

    bool uses_remaining_kidney_review_delay(const Allocation& run) const {
        return (schedule.remaining_kidney_review_delay || schedule.remaining_kidney_confirmation) &&
            !run.restored && run.source_donor<0 && !run.en_bloc && !run.rescue;
    }

    std::array<Time,2> remaining_confirmation_delays(int index,int mate) const {
        // The same quantile is used for both program relationships and persists as ranks advance.
        const auto draw_key=mix(allocation_key(index,mate,998));
        return (*schedule.remaining_kidney_confirmation)[draw_key%Schedule::confirmation_samples];
    }

    bool waiting_to_review_remaining_kidney(int index,const Offer& row) const {
        const auto& run=allocations[index];
        if (!uses_remaining_kidney_review_delay(run) || num(run,Slot::open)!=1) return false;
        const int mate=run.slots[0]==Slot::open ? 1 : 0;
        const auto state=run.slots[mate];
        const Time committed=run.accepted_at[mate];
        if ((state!=Slot::held && state!=Slot::placed) || committed<0) return false;
        Time delay=schedule.remaining_kidney_review_delay;
        if (schedule.remaining_kidney_confirmation) {
            // A fresh notice after the first commitment starts its normal intake clock.
            if (row.first_notice_order!=1 || committed!=run.first_acceptance_at || run.accepted_program[mate]<0)
                return false;
            const bool different=candidate(row.listing).center!=run.accepted_program[mate];
            delay=remaining_confirmation_delays(index,mate)[different];
        }
        return now-committed<delay;
    }

    void advance(int index) {
        auto& a=allocations[index];
        if (a.rescue) {
            advance_rescue(index);
            return;
        }
        if (a.early_opening_at>=0 && now>=a.early_opening_at && now<a.expiry &&
            !a.combined_blocks_kidney && !a.sides_waiting_for_candidate_updates && open_offer_units(a)>0) {
            a.early_opening_at=-1;
            release(index,true);
            return;
        }
        if (now>=a.expiry) return;
        if (a.combined_blocks_kidney || a.sides_waiting_for_candidate_updates)
            return trace_queue_wait(index,"allocation_paused");
        if (a.ranked_batch && a.ranked_batch->waiting_for_confirmation) {
            if (std::ranges::any_of(a.ranked_batch->reviews,[](const auto& entry){ return entry.second.position>=0; }))
                return trace_queue_wait(index,"donor_confirmation");
            settle_ranked_batch(index);
            return;
        }
        if (!primary_capacity(index))
            return trace_queue_wait(index,open_offer_units(a)>0 ? "primary_in_progress" : "no_open_kidney");
        if (a.cold_final_at>=0 && !a.cold_final_attempted && now>=a.cold_final_at) {
            if (pending_donor_primaries(index)) return trace_queue_wait(index,"primary_in_progress");
            if (start_cold_final_batch(index))
                return trace_queue_wait(index,a.ranked_batch ? "primary_in_progress" : "allocation_paused");
        }
        if (a.out_of_sequence_review_pending && try_out_of_sequence(index))
            a.out_of_sequence_review_pending=false;
        if (a.out_of_sequence_target>=0) {
            const int pos=a.out_of_sequence_target;
            auto& row=a.ranks[pos];
            const auto still_ahead=[&](const Offer& earlier) {
                return can_reach_primary(earlier.status) && person(earlier.listing)!=person(row.listing) &&
                    eligible_for_out_of_sequence(index,earlier);
            };
            if (a.front<static_cast<std::size_t>(pos) && eligible_for_out_of_sequence(index,row) &&
                    std::any_of(a.ranks.begin()+a.front,a.ranks.begin()+pos,still_ahead)) {
                if (row.status==Status::awaiting) return trace_queue_wait(index,"initial_response",row.rank);
                if (row.status==Status::provisional ||
                    (row.status==Status::not_sent && schedule.out_of_sequence->primary_without_initial_review)) {
                    if (!offer_primary_to_available_side(index,pos,true))
                        return trace_queue_wait(index,now<a.ready ? "donor_information" : "allocation_paused");
                }
            }
            a.out_of_sequence_target=-1;
            if (!row.out_of_sequence && schedule.out_of_sequence->maximum_attempts>1) {
                log_out_of_sequence(index,row,"target_closed_before_primary");
                retry_out_of_sequence(index);
            }
            if (!primary_capacity(index)) return trace_queue_wait(index,"primary_in_progress");
        }
        bool awaiting_availability=false;
        for (auto pos=a.front;pos<a.ranks.size();++pos) {
            auto& row=a.ranks[pos];
            if (can_reach_primary(row.status) && !registrations[row.listing].active) stage(a,row,Status::no);
            if (can_reach_primary(row.status) && !can_notify_pair(a,row)) bypass_dual(index,row);
            if (can_reach_primary(row.status) && row.refused_sides &&
                !free_for_recipient(a,row,0) && !free_for_recipient(a,row,1)) {
                const auto other=a.slots[row.refused_sides==1 ? 1 : 0];
                if (other==Slot::open || other==Slot::held) {
                    awaiting_availability=true;
                    continue;
                }
                stage(a,row,Status::no);
            }
            if (!can_reach_primary(row.status)) {
                if (pos==a.front) ++a.front;
                continue;
            }
            if (!available(row.listing)) {
                defer_until_hold_ends(index,static_cast<int>(pos));
                awaiting_availability=true;
                continue;
            }
            if (row.dual && pending_primaries(a)) return trace_queue_wait(index,"primary_in_progress");
            // A second registration can be reconsidered after this person's current reply.
            if (person_has_primary(index,row.listing)) {
                awaiting_availability=true;
                continue;
            }
            if (row.status==Status::not_sent) {
                // The fitted filter draw is fixed for this match. Documented rules can
                // change with wall time and are evaluated when the notice is attempted.
                if (bypass_offer_filter(index,row,/*evaluate_documented=*/false))
                    record_original_offer_event(out.initial_responses,index,row,"fixed_filter_at_priority");
                else if (!handle_single_priority_notice(index,static_cast<int>(pos)))
                    reschedule(index,now,WaveTiming::priority);
                if (row.status==Status::no) {
                    if (pos==a.front) ++a.front;
                    continue;
                }
                return trace_queue_wait(index,row.status==Status::awaiting ? "initial_response" : "priority_notice",row.rank);
            }
            if (row.status!=Status::provisional) return trace_queue_wait(index,"initial_response",row.rank);
            if (row.combined==CompanionOrgan::none && waiting_to_review_remaining_kidney(index,row))
                return trace_queue_wait(index,"remaining_kidney_review_wait",row.rank);
            if (policy.ranked_batch && a.batch_threshold.batch && row.rank>=a.batch_threshold.rank && !row.dual &&
                row.combined==CompanionOrgan::none) {
                if (pending_donor_primaries(index)) return trace_queue_wait(index,"primary_in_progress");
                if (start_ranked_batch(index,pos))
                    return trace_queue_wait(index,now<a.ready ? "donor_information" :
                        a.ranked_batch ? "primary_in_progress" : "allocation_paused");
            }
            if (!offer_primary_to_available_side(index,static_cast<int>(pos)))
                return trace_queue_wait(index,now<a.ready ? "donor_information" : "allocation_paused");
            if (!primary_capacity(index)) return trace_queue_wait(index,"primary_in_progress");
        }
        if (awaiting_availability) return trace_queue_wait(index,"candidate_or_side_unavailable");
        if (pending_primaries(a)) return trace_queue_wait(index,"primary_in_progress");
        if (invite_candidate_updates(index)) return trace_queue_wait(index,"allocation_paused");
        if (num(a,Slot::held)==0) expire(index);
        else trace_queue_wait(index,"no_eligible_rank");
    }

    int available_kidney_mask(const Allocation& run,const Offer& row) const {
        return free_for_recipient(run,row,0) | (free_for_recipient(run,row,1)<<1);
    }

    bool start_ranked_batch(int index,std::size_t first) {
        auto& run=allocations[index];
        const Time deadline=std::min(now+policy.ranked_batch->window,run.expiry-1);
        if (deadline<=now) return false;
        std::vector<std::pair<int,int>> candidates;
        std::unordered_set<int> recipients;
        for (std::size_t pos=first;pos<run.ranks.size() &&
                std::ssize(candidates)<run.batch_threshold.batch;++pos) {
            const auto& row=run.ranks[pos];
            if (row.status!=Status::provisional || !available(row.listing)) continue;
            if (row.dual || row.combined!=CompanionOrgan::none) break;
            const int mask=available_kidney_mask(run,row);
            if (!mask || !recipients.insert(person(row.listing)).second) continue;
            // A later program may have a different confirmation clock than the batch head.
            if (schedule.remaining_kidney_confirmation && waiting_to_review_remaining_kidney(index,row)) break;
            if (!ready_for_primary(index,static_cast<int>(pos),mask)) return true;
            candidates.emplace_back(static_cast<int>(pos),mask);
        }
        if (candidates.empty()) return false;
        open_final_batch(index,candidates,deadline);
        return true;
    }

    bool start_cold_final_batch(int index) {
        auto& run=allocations[index];
        const auto& setting=*policy.cold_final_batch;
        const Time deadline=std::min(now+setting.window,run.expiry-1);
        if (deadline<=now) {
            run.cold_final_attempted=true;
            return false;
        }
        std::vector<std::pair<int,int>> candidates;
        std::unordered_set<int> recipients, programs;
        const int opo=donor(index).opo;
        int unnotified=0, awaiting=0, nonlocal=0;
        const auto limit=setting.candidate_cap ? setting.candidate_cap : static_cast<int>(run.ranks.size());
        for (auto pos=run.front;pos<run.ranks.size() && std::ssize(candidates)<limit;++pos) {
            const auto& row=run.ranks[pos];
            if (!can_reach_primary(row.status) || !eligible_for_out_of_sequence(index,row)) continue;
            const auto& recipient=candidate(row.listing);
            const bool local=opo>=0 && recipient.opo==opo;
            if (setting.local_only && !local) continue;
            const int mask=available_kidney_mask(run,row);
            if (!mask || waiting_to_review_remaining_kidney(index,row) || !recipients.insert(person(row.listing)).second)
                continue;
            if (!ready_for_primary(index,static_cast<int>(pos),mask)) return true;
            candidates.emplace_back(static_cast<int>(pos),mask);
            programs.insert(recipient.center);
            unnotified+=row.status==Status::not_sent;
            awaiting+=row.status==Status::awaiting;
            nonlocal+=!local;
        }
        run.cold_final_attempted=true;
        const Time clamp=schedule.arrivals[index].clamp;
        out.cold_final_batches << policy.name << ',' << donor_id(index) << ',' << clamp+setting.cold_seconds << ','
            << now << ',' << now-clamp << ',' << deadline << ',' << setting.local_only << ',' << setting.candidate_cap << ','
            << open_offer_units(run) << ',' << programs.size() << ',' << candidates.size() << ',' << unnotified << ','
            << awaiting << ',' << nonlocal << '\n';
        if (candidates.empty()) return false;
        run.noticed+=candidates.size();
        run.program_notices+=programs.size();
        run.centers.insert(programs.begin(),programs.end());
        run.batch_threshold.batch=limit;
        open_final_batch(index,candidates,deadline,true);
        return true;
    }

    void open_final_batch(int index,const std::vector<std::pair<int,int>>& candidates,Time deadline,bool cold=false) {
        auto& run=allocations[index];
        std::unordered_set<int> centers;
        for (const auto& [position,mask]:candidates) centers.insert(candidate(run.ranks[position].listing).center);
        run.ranked_batch=std::make_unique<RankedBatch>();
        run.ranked_batch->deadline=deadline;
        run.ranked_batch->settle_at=deadline;
        out.ranked_batches << policy.name << ',' << donor_id(index) << ',' << now << ",opened," << deadline << ','
            << run.batch_threshold.rank << ',' << run.batch_threshold.batch << ',' << run.ranks[candidates.front().first].rank << ','
            << candidates.size() << ',' << centers.size() << ",0,0\n";
        for (const auto [position,mask]:candidates) {
            const auto& row=run.ranks[position];
            std::optional<double> biopsy;
            const int side=mask==3 ? (draw(offer_key(index,row,215+row.opo_selects_side))<
                primary_left_probability(index,row,biopsy) ? 0 : 1) : (mask==2);
            start_primary(index,position,side,mask,cold);
        }
        add(deadline,Kind::ranked_batch_settle,index);
    }

    void settle_ranked_batch(int index) {
        auto& run=allocations[index];
        auto& batch=*run.ranked_batch;
        int consented=0, assigned=0;
        const int first_rank=run.ranks[batch.reviews.begin()->first].rank;
        const auto commitment_ready=schedule.arrivals[donor_id(index)].commitment_ready;
        if (!batch.waiting_for_confirmation && commitment_ready && now<*commitment_ready) {
            int timely_consents=0;
            for (auto& [position,review]:batch.reviews) {
                if (review.position<0) continue;
                if (review.batch_consent) ++timely_consents;
                else expire_ranked_batch_review(index,position,review);
            }
            if (timely_consents) {
                batch.waiting_for_confirmation=true;
                batch.settle_at=*commitment_ready<run.expiry ? *commitment_ready : -1;
                out.ranked_batches << policy.name << ',' << donor_id(index) << ',' << now << ",awaiting_confirmation,"
                    << batch.deadline << ',' << run.batch_threshold.rank << ',' << run.batch_threshold.batch << ','
                    << first_rank << ',' << batch.reviews.size() << ",0," << timely_consents << ",0\n";
                if (batch.settle_at>=0) add(batch.settle_at,Kind::ranked_batch_settle,index);
                trace_queue_wait(index,"donor_confirmation");
                return;
            }
        }
        std::map<int,int> awards;
        int leading_position=-1, leading_sides=0;
        for (const auto& [position,review]:batch.reviews) {
            if (review.position<0 || !review.batch_consent) continue;
            const auto& row=run.ranks[position];
            if (!available(row.listing) || !kidney_eligible(row.listing,row.combined)) continue;
            const int mask=review.accepted_sides&available_kidney_mask(run,row);
            if (!mask) continue;
            if (leading_position<0) {
                leading_position=position;
                leading_sides=mask;
                awards.emplace(position,(mask&(1<<review.side)) ? review.side : 1-review.side);
                continue;
            }
            auto& leading_side=awards.at(leading_position);
            if (mask&(1<<(1-leading_side))) {
                awards.emplace(position,1-leading_side);
                break;
            }
            if (leading_sides==3) {
                awards.emplace(position,leading_side);
                leading_side=1-leading_side;
                break;
            }
        }
        for (auto& [position,review]:batch.reviews) {
            if (review.position<0) continue;
            const auto& row=run.ranks[position];
            if (review.batch_consent) {
                ++consented;
                if (!available(row.listing) || !kidney_eligible(row.listing,row.combined)) {
                    decline(index,position,review,PrimaryOutcome::candidate_unavailable,"ranked_batch_unavailable_at_settlement");
                    continue;
                }
                if (const auto award=awards.find(position);award!=awards.end()) {
                    accept_patient(index,position,award->second);
                    assigned+=run.holds[award->second]==position;
                } else {
                    decline(index,position,review,PrimaryOutcome::allocation_ended_after_contact,"ranked_batch_no_side_awarded");
                }
                continue;
            }
            expire_ranked_batch_review(index,position,review);
        }
        out.ranked_batches << policy.name << ',' << donor_id(index) << ',' << now << ",settled," << batch.deadline << ','
            << run.batch_threshold.rank << ',' << run.batch_threshold.batch << ',' << first_rank << ','
            << batch.reviews.size() << ",0," << consented << ',' << assigned << '\n';
        run.ranked_batch.reset();
        advance_donor(index);
    }

    void expire_ranked_batch_review(int index,int position,PrimaryOffer& review) {
        ++allocations[index].expired_primary;
        decline(index,position,review,review.patient_reached ? PrimaryOutcome::patient_deadline :
            PrimaryOutcome::program_deadline,"ranked_batch_deadline");
    }

    bool ready_for_primary(int index,int position,int sides) {
        auto& run=allocations[index];
        const auto& row=run.ranks[position];
        if (now<run.ready) return false;
        if (row.route!=OfferRoute::national_assistance || run.organ_center_assisted ||
            (run.released_assisted_sides&sides)==sides) return true;
        if (!run.organ_center_pending) {
            run.organ_center_pending=true;
            ++run.organ_center_requests;
            log(index,row,"organ_center_assistance_requested");
            add(now,Kind::organ_center_assistance,index,position);
        }
        return false;
    }

    bool offer_primary_to_available_side(int index,int position,bool out_of_sequence=false) {
        auto& run=allocations[index];
        auto& row=run.ranks[position];
        const bool pair=paired_offer(run,row);
        int side=free_for_recipient(run,row,0) ? 0:1;
        const bool choose_side=!pair && side==0 && free_for_recipient(run,row,1);
        double left_probability=0.;
        std::optional<double> biopsy;
        if (choose_side) {
            const int actor=row.opo_selects_side;
            left_probability=primary_left_probability(index,row,biopsy);
            side=draw(offer_key(index,row,215+actor))<left_probability ? 0 : 1;
        }
        if (!ready_for_primary(index,position,pair ? 3 : 1<<side)) return false;
        if (out_of_sequence) {
            row.out_of_sequence=true;
            row.targeted_side=side;
            row.targeted_difficult=run.difficult_sides&(1<<side);
            row.targeted_without_initial_review=row.status==Status::not_sent;
            log(index,row,"out_of_sequence_primary");
        }
        if (choose_side) {
            const int actor=row.opo_selects_side;
            const bool left=side==0;
            ++run.kidney_side_selections[actor];
            run.left_kidney_selections[actor]+=left;
            if (out.kidney_side_decisions.is_open()) {
                out.kidney_side_decisions << policy.name << ',' << donor_id(index) << ',' << now << ',' << row.rank
                    << ',' << (actor ? "opo" : "program") << ',' << candidate(row.listing).center << ',';
                if (biopsy) out.kidney_side_decisions << *biopsy;
                out.kidney_side_decisions << ',' << left_probability << ',' << (left ? "left" : "right") << '\n';
            }
            if (row.opo_selects_side)
                log(index,row,left ? "host_opo_assigned_left_kidney" : "host_opo_assigned_right_kidney");
            else log(index,row,left ? "transplant_program_chose_left_kidney" : "transplant_program_chose_right_kidney");
        }
        start_primary(index,position,side);
        return true;
    }

    double primary_left_probability(int index,const Offer& row,std::optional<double>& biopsy) const {
        const int actor=row.opo_selects_side;
        double left_probability=schedule.first_kidney_left[actor];
        if (!actor && !schedule.first_kidney_left_by_program.empty())
            left_probability=schedule.first_kidney_left_by_program[candidate(row.listing).center];
        if (schedule.kidney_side_biopsy) {
            biopsy=allocations[donor_id(index)].kidney_scar_difference;
            if (biopsy && left_probability>0 && left_probability<1) {
                const auto [intercept,slope]=(*schedule.kidney_side_biopsy)[actor];
                const double log_odds=std::log(left_probability/(1-left_probability))+intercept+slope*(*biopsy);
                left_probability=1/(1+std::exp(-log_odds));
            }
        }
        return left_probability;
    }

    void log_candidate_update_run(int index,const char* event,int sides) {
        out.candidate_updates << policy.name << ',' << donor_id(index) << ',' << now << ',' << event << ',' << sides << '\n';
    }

    bool invite_candidate_updates(int index) {
        auto& run=allocations[index];
        const Time window=policy.unaccepted_kidney_update_seconds;
        if (!window || run.invited_candidate_updates || run.source_donor>=0 || run.restored ||
            !run.kidney_only_list_started || now+window>=run.expiry) return false;
        int open=0;
        for (int side=0;side<2;++side)
            if (run.slots[side]==Slot::open && run.furthest[side]!=KidneyProgress::accepted) open|=1<<side;
        if (!open || (run.en_bloc && open!=3)) return false;
        run.invited_candidate_updates=true;
        run.sides_waiting_for_candidate_updates=open;
        log_candidate_update_run(index,"candidate_updates_invited",open);
        add(now+window,Kind::reexecute_after_candidate_updates,index);
        return true;
    }

    void rerun_after_candidate_updates(int index) {
        auto& prior=allocations[index];
        int open=prior.sides_waiting_for_candidate_updates;
        prior.sides_waiting_for_candidate_updates=0;
        for (int side=0;side<2;++side)
            if (prior.slots[side]!=Slot::open) open&=~(1<<side);
        if (now>=prior.expiry) return;
        if (!open || (prior.en_bloc && open!=3)) {
            add(now,Kind::advance,index);
            return;
        }
        const int next=prepare_followup_match(index,donor_id(index),open);
        transfer_sides(next);
        auto& rerun=allocations[next];
        rerun.match_update=MatchUpdate::candidate_information;
        rerun.primary_tried=prior.primary_tried;
        rerun.ready=std::max(now,prior.ready);
        if (num(prior,Slot::open)+num(prior,Slot::held)==0) finish(index);
        log_candidate_update_run(next,"match_reexecuted_after_candidate_updates",open);
        rank_run(next,prior.ranking_origin.value_or(donor(index).allocation_origin()),prior.ranking_exclusions.get(),
                 "ranked_after_candidate_updates");
        start_notices(next);
        if (!prior.finished && num(prior,Slot::open)>0) add(now,Kind::advance,index);
    }

    void start_primary(int index,int position,int side,int batch_sides=0,bool cold_batch=false) {
        auto& a=allocations[index];
        auto& row=a.ranks[position];
        const bool pair=paired_offer(a,row);
        const auto other_state=a.slots[1-side];
        if (schedule.program_proxy_by_rank) {
            row.response_rank_group=0;
            const bool before_first=a.first_acceptance_at<0;
            if (!a.restored && a.source_donor<0 && (batch_sides || a.front==static_cast<std::size_t>(position)) &&
                    row.combined==CompanionOrgan::none && !row.dual && !a.en_bloc) {
                if (schedule.program_proxy_by_phase) {
                    const bool remaining=other_state==Slot::held || other_state==Slot::placed;
                    if (!row.out_of_sequence && (before_first || remaining) && row.rank<=phase_response_rank_limits.back()) {
                        const auto band=std::lower_bound(phase_response_rank_limits.begin(),phase_response_rank_limits.end(),
                                                         row.rank)-phase_response_rank_limits.begin();
                        row.response_rank_group=1+band+remaining*phase_response_rank_limits.size();
                    }
                } else if (before_first) {
                    constexpr std::array cuts{1,5,30,100};
                    row.response_rank_group=1+(std::lower_bound(cuts.begin(),cuts.end(),row.rank)-cuts.begin());
                }
            }
        }
        // The first primary for this kidney receives the required information
        // now (it cannot precede readiness). Later primary notices start 30 min.
        const int limit=a.primary_tried[side] || (pair && a.primary_tried[1]) ? 30*60 : hour;
        a.primary_tried[side]=true;
        if (pair) a.primary_tried[1]=true;
        const Time deadline=batch_sides ? a.ranked_batch->deadline : std::min(a.expiry,now+limit);
        if (batch_sides) {
            auto& review=a.ranked_batch->reviews[position];
            review={position,deadline};
            review.side=side;
            review.offered_sides=batch_sides;
            ++registrations[row.listing].kidney_primary_reviews;
            for (int offered=0;offered<2;++offered)
                if (batch_sides&(1<<offered)) a.primary_tried[offered]=true;
        } else set_primary(a,side,position,deadline);
        auto& primary=batch_sides ? a.ranked_batch->reviews.at(position) : a.primary[side];
        primary.opened_at=now;
        if (cold_batch && row.status!=Status::provisional) {
            const double multiplier=center_interest_factor(candidate(row.listing).center);
            primary.passed_initial_interest=draw(offer_key(index,row,101))<initial_interest_probability(index,row,now,multiplier);
        }
        // Waiting for a team does not change the refusal clock assigned to the offer.
        primary.refusal_bound=schedule.primary_refusal_cap.value_or(0);
        if (a.first_acceptance_at<0 && schedule.first_primary_refusal_cap)
            primary.refusal_bound=*schedule.first_primary_refusal_cap;
        if (schedule.primary_refusal_delays) {
            const bool remaining=other_state==Slot::held || other_state==Slot::placed;
            const auto band=std::ranges::lower_bound(refusal_delay_rank_limits,row.rank)-refusal_delay_rank_limits.begin();
            primary.refusal_bound=(*schedule.primary_refusal_delays)[remaining][band][mix(offer_key(index,row,397))%samples];
        }
        if (schedule.deep_first_difficulty_odds && !a.restored && a.source_donor<0 && !pair &&
            !a.en_bloc && !row.dual && row.combined==CompanionOrgan::none && !row.out_of_sequence &&
            row.rank>500 && a.first_acceptance_at<0)
            primary.difficulty_odds=(*schedule.deep_first_difficulty_odds)[kdpi_group(donor(index).kdpi)];
        if (schedule.deep_remaining_difficulty_odds && !a.restored && a.source_donor<0 && !pair &&
            !row.out_of_sequence && row.rank>500 && (other_state==Slot::held || other_state==Slot::placed))
            primary.difficulty_odds=(*schedule.deep_remaining_difficulty_odds)[kdpi_group(donor(index).kdpi)];
        if (schedule.remaining_program_relation_odds && row.response_rank_group>phase_response_rank_limits.size() &&
            a.accepted_program[1-side]>=0) {
            const bool same=candidate(row.listing).center==a.accepted_program[1-side];
            primary.response_odds=(*schedule.remaining_program_relation_odds)[same];
        }
        if (schedule.remaining_kidney_odds && !a.restored && a.source_donor<0 && !pair && !row.out_of_sequence &&
            (batch_sides || a.front==static_cast<std::size_t>(position)) && (other_state==Slot::held || other_state==Slot::placed))
            primary.response_odds=remaining_kidney_response_odds(index,row);
        if (!schedule.program_rank_odds.empty() && !a.restored && a.source_donor<0 && !pair && !row.out_of_sequence &&
            row.combined==CompanionOrgan::none)
            primary.response_odds*=ranked_program_odds(index,row)[a.first_acceptance_at>=0];
        if (out.primary_rank_outcomes.is_open() && !a.restored && a.source_donor<0 && !pair) {
            const auto rank_band=std::lower_bound(primary_rank_limits.begin(),primary_rank_limits.end(),row.rank)
                -primary_rank_limits.begin();
            const auto other=static_cast<std::size_t>(a.slots[1-side]);
            const bool difficult=a.difficult_sides & (1<<side);
            primary.outcome_group=(rank_band*kidney_slot_names.size()+other)*kidney_difficulty_groups+difficult;
            ++primary_rank_outcomes[primary.outcome_group].opened;
        }
        stage(a,row,Status::primary);
        record_original_offer_event(out.final_responses,index,row,"primary");
        record_rank_reach(index,row,RankReach::primary);
        record_kidney_progress(index,side,KidneyProgress::primary,pair);
        const int original=donor_id(index);
        auto& first_primary=allocations[original].first_primary_at;
        if ((a.source_donor<0 || a.match_update!=MatchUpdate::none) && first_primary<0 &&
            original>=schedule.restored_count() && out.first_primary.is_open()) {
            const bool all_refused=std::all_of(a.ranks.begin(),a.ranks.begin()+position,
                    [](const Offer& offer){ return offer.initial_refused || offer.combined!=CompanionOrgan::none; });
            const char* prefix=row.rank==1 ? "rank_one" : all_refused ? "explicit_initial_refusals" : "other";
            out.first_primary << policy.name << ',' << original << ',' << now << ',' << row.rank << ',' << prefix << '\n';
            first_primary=now;
        }
        ++a.primaries;
        const int offered_sides=pair ? 3 : 1<<side;
        const int release_assisted=a.released_assisted_sides&offered_sides;
        if (release_assisted) log_released_assistance(index,"primary_review",release_assisted,row.rank);
        if (row.route!=OfferRoute::local) {
            if (a.organ_center_assisted || release_assisted==offered_sides) ++a.national_assisted_primaries;
            else ++a.national_direct_primaries;
        }
        a.dual_primary_calls+=row.dual;
        if (a.first_primary_at<0) a.first_primary_at=now;
        log(index,row,cold_batch ? "cold_final_batch_primary" : batch_sides ? "ranked_batch_primary" :
            limit==hour ? "initial_primary" : "backup_promoted_to_primary");
        mark_entrant(index,row.listing,EntrantProgress::primary);
        if (schedule.primary_review_start_delay) {
            if (!batch_sides) add(deadline,Kind::primary_deadline,index,position);
            if (schedule.primary_review_start_delay<deadline-now) {
                const Time start=now+schedule.primary_review_start_delay;
                primary.start_review_at=start;
                add(start,Kind::primary_review_start,index,position);
            }
        } else {
            dispatch_or_begin_primary(index,position,primary,batch_sides!=0);
        }
    }

    void dispatch_or_begin_primary(int index,int position,PrimaryOffer& primary,bool deadline_scheduled) {
        primary.queued_at=now;
        if (primary_programs.empty()) {
            begin_primary_program_review(index,position,primary,deadline_scheduled);
            return;
        }
        auto& run=allocations[index];
        if (!deadline_scheduled) add(primary.deadline,Kind::primary_deadline,index,position);
        const int center=candidate(run.ranks[position].listing).center;
        primary_programs[center].queue.push_back({index,position});
        dispatch_program_work(center,true);
    }

    void occupy_primary_team(int index,int side) {
        occupy_primary_team(index,allocations[index].primary[side]);
    }
    void occupy_primary_team(int index,PrimaryOffer& primary) {
        auto& run=allocations[index];
        const auto& row=run.ranks[primary.position];
        primary.reviewing_program=candidate(row.listing).center;
        ++primary_programs[primary.reviewing_program].active;
    }

    void dispatch_primary_reviews(int center) {
        auto& program=primary_programs[center];
        while (program.active<schedule.primary_program_teams && !program.queue.empty() && shared_team_available(center)) {
            const auto job=program.queue.front();
            program.queue.pop_front();
            auto& run=allocations[job.run];
            auto* primary=find_primary(run,job.item);
            if (!primary || now>=primary->deadline) continue;
            occupy_primary_team(job.run,*primary);
            begin_primary_program_review(job.run,job.item,*primary,true);
        }
    }

    void begin_primary_program_review(int index,int position,PrimaryOffer& primary,bool deadline_scheduled) {
        auto& run=allocations[index];
        auto& row=run.ranks[position];
        primary.program_started_at=now;
        primary.program_trace_center=candidate(row.listing).center;
        if (deadline_scheduled) log(index,row,"primary_program_review_started");
        if (out.primary_program_starts.is_open())
            out.primary_program_starts << policy.name << ',' << donor_id(index) << ',' << index << ','
                << candidate(row.listing).center << ',' << row.rank << ',' << primary.opened_at << ','
                << now << ',' << primary.deadline << '\n';
        schedule_program_reply(index,position,primary,deadline_scheduled);
    }

    void release_primary_team(PrimaryOffer& primary) {
        const int center=primary.reviewing_program;
        if (center<0) return;
        primary.reviewing_program=-1;
        auto& program=primary_programs[center];
        --program.active;
        if (!program.queue.empty() || (schedule.shared_program_teams && !programs[center].queue.empty()))
            add(now,Kind::primary_dispatch,center);
    }

    void schedule_program_reply(int index,int position,PrimaryOffer& primary,bool deadline_scheduled) {
        auto& a=allocations[index];
        auto& row=a.ranks[position];
        const Time deadline=primary.deadline;
        auto lag=primary_lag(index,row,false);
        const auto refusal_bound=primary.refusal_bound;
        const auto would_call=[&](Time at) {
            const int mask=primary.offered_sides ? primary.offered_sides : 1<<primary.side;
            for (int side=0;side<2;++side)
                if ((mask&(1<<side)) && modeled_program_call(index,row,primary,side,at)) return true;
            return false;
        };
        if (refusal_bound && lag && *lag>refusal_bound &&
                row.program_decision<0 && !schedule.clinical.applies(DecisionStage::program,candidate(row.listing).center) &&
                !a.restored && a.source_donor<0 && !paired_offer(a,row) && !a.en_bloc && !row.dual &&
                row.combined==CompanionOrgan::none && !row.out_of_sequence &&
                !would_call(now+*lag) &&
                (schedule.primary_clamp_odds.empty() || !would_call(now+refusal_bound))) {
            lag=refusal_bound;
            primary.accelerated_refusal=true;
        }
        if (lag && now+*lag<=deadline) add(now+*lag,Kind::primary_reply,index,position);
        if (deadline_scheduled) return;
        if (lag && now+*lag<deadline && deadline<=schedule.horizon) {
            // A prompt program reply can close the review before its deadline.
            // Reserve its original tie order in case the review remains open.
            primary.deadline_order=serial++;
            ++unqueued_primary_deadlines;
        } else add(deadline,Kind::primary_deadline,index,position);
    }

    void record_kidney_progress(int index,int side,KidneyProgress stage,bool pair) {
        // Keep progress with the recovered kidney across a release and re-match.
        const int original=donor_id(index);
        auto& origin=allocations[original];
        auto& furthest=origin.furthest[side];
        furthest=std::max(furthest,stage);
        if (pair) origin.furthest[1]=std::max(origin.furthest[1],stage);
        if (!out.kidney_side_stages.is_open() || original<schedule.restored_count()) return;
        for (int traced=side;traced<=(pair ? 1 : side);++traced) {
            const int mate=1-traced;
            const int mate_run=origin.released_runs[mate];
            const auto slot=mate_run>=0 ? allocations[mate_run].slots[mate] : origin.slots[mate];
            out.kidney_side_stages << policy.name << ',' << original << ',' << index << ',' << traced << ',' << now << ','
                << kidney_progress_names[static_cast<std::size_t>(stage)] << ',' << kidney_slot_names[static_cast<std::size_t>(slot)]
                << ',' << static_cast<bool>(allocations[index].difficult_sides&(1<<traced)) << ',' << pair << '\n';
        }
    }

    void set_primary(Allocation& run,int side,int position,Time deadline) {
        run.primary[side]={position,deadline};
        run.primary[side].side=side;
        ++registrations[run.ranks[position].listing].kidney_primary_reviews;
    }

    void clear_primary(int index,int side,PrimaryOutcome outcome) {
        clear_primary(index,allocations[index].primary[side],outcome);
    }
    void clear_primary(int index,PrimaryOffer& primary,PrimaryOutcome outcome) {
        auto& run=allocations[index];
        const auto& row=run.ranks[primary.position];
        save_primary_work(index,primary,now,primary_outcome_names[static_cast<std::size_t>(outcome)]);
        release_primary_team(primary);
        if (row.out_of_sequence && outcome!=PrimaryOutcome::accepted)
            log_out_of_sequence(index,row,primary_outcome_names[static_cast<std::size_t>(outcome)]);
        ++run.primary_outcomes[primary.side][static_cast<std::size_t>(outcome)];
        if (const int group=primary.outcome_group;group>=0)
            ++primary_rank_outcomes[group].closed[static_cast<std::size_t>(outcome)];
        --registrations[row.listing].kidney_primary_reviews;
        primary={};
    }

    void save_primary_work(int index,PrimaryOffer& primary,Time end,const char* outcome) {
        if (!out.primary_program_work.is_open() || primary.program_reported || primary.position<0 ||
            (primary.opened_at<0 && primary.queued_at<0)) return;
        const auto& run=allocations[index];
        const auto& row=run.ranks[primary.position];
        const int program=primary.program_trace_center>=0 ? primary.program_trace_center : candidate(row.listing).center;
        out.primary_program_work << policy.name << ',' << donor_id(index) << ',' << index << ',' << program << ','
            << row.rank << ',' << (primary.offered_sides!=0) << ',' << run.restored << ','
            << std::max<Time>(0,primary.opened_at) << ',' << primary.queued_at << ','
            << primary.program_started_at << ',' << end << ',' << primary.deadline << ',' << outcome << '\n';
        primary.program_reported=true;
    }

    void save_pending_primary_work() {
        for (int index=0;index<static_cast<int>(allocations.size());++index) {
            auto& run=allocations[index];
            for (auto& primary:run.primary) save_primary_work(index,primary,schedule.horizon,"horizon");
            if (run.ranked_batch)
                for (auto& [position,primary]:run.ranked_batch->reviews)
                    save_primary_work(index,primary,schedule.horizon,"horizon");
        }
    }

    void save_primary_rank_outcomes() {
        for (std::size_t group=0;group<primary_rank_outcomes.size();++group) {
            const auto& cell=primary_rank_outcomes[group];
            if (!cell.opened) continue;
            const auto rank_and_slot=group/kidney_difficulty_groups;
            const auto rank=rank_and_slot/kidney_slot_names.size();
            const bool difficult=group%kidney_difficulty_groups;
            out.primary_rank_outcomes << policy.name << ',' << (rank ? primary_rank_limits[rank-1]+1 : 1)
                << ',' << (rank<primary_rank_limits.size() ? primary_rank_limits[rank] : 0) << ','
                << kidney_slot_names[rank_and_slot%kidney_slot_names.size()] << ',' << cell.opened << ',' << cell.patient_called
                << ',' << difficult;
            for (const int count:cell.closed) out.primary_rank_outcomes << ',' << count;
            const int pending=cell.opened-std::accumulate(cell.closed.begin(),cell.closed.end(),0);
            if (pending<0) throw std::logic_error("More primary reviews closed than opened in a rank group");
            out.primary_rank_outcomes << ',' << pending << '\n';
        }
    }

    int close_unavailable_primaries(int listing,const char* reason) {
        auto& remaining=registrations[listing].kidney_primary_reviews;
        if (!remaining) return 0;
        int closed=remaining;
        for (int index=0;index<static_cast<int>(allocations.size()) && remaining;++index) {
            const auto& run=allocations[index];
            for (int side=0;side<2;++side) {
                const int position=run.primary[side].position;
                if (position>=0 && run.ranks[position].listing==listing)
                    decline(index,position,side,PrimaryOutcome::candidate_unavailable,reason);
            }
            if (run.ranked_batch) {
                for (auto& [position,primary]:run.ranked_batch->reviews) {
                    if (primary.position>=0 && run.ranks[position].listing==listing)
                        decline(index,position,primary,PrimaryOutcome::candidate_unavailable,reason);
                }
            }
        }
        if (remaining) throw std::logic_error("Could not find an outstanding kidney primary review");
        return closed;
    }

    bool release_registration_hold(int listing,HoldRelease reason) {
        const auto& patient=people[person(listing)];
        if (!patient.busy()) return false;
        const auto& match=allocations[patient.hold_run];
        const auto& offer=match.ranks[match.holds[patient.hold_side]];
        if (offer.listing!=listing || (reason==HoldRelease::candidate_inactive && kidney_eligible(listing,offer.combined)))
            return false;
        release_held(patient.hold_run,patient.hold_side,reason);
        return true;
    }

    void decline(int index,int j,int side,PrimaryOutcome outcome,const char* reason) {
        decline(index,j,allocations[index].primary[side],outcome,reason);
    }
    void decline(int index,int j,PrimaryOffer& primary,PrimaryOutcome outcome,const char* reason) {
        auto& a=allocations[index];
        auto& o=a.ranks[j];
        stage(a,o,Status::no);
        log(index,o,reason);
        clear_primary(index,primary,outcome);
        if (o.out_of_sequence) retry_out_of_sequence(index);
        advance_donor(index);
        request_backup_refill(index);
    }
    const ProgramProxyCell* recorded_responses(int run,const Offer& offer) const {
        if (schedule.program_proxy.empty()) return nullptr;
        const auto& d=donor(run);
        int cell=4*kdpi_group(d.kdpi)+2*d.dcd+(offer.distance>250);
        const auto& c=candidate(offer.listing);
        int group=0;
        if (schedule.program_proxy_by_rank) {
            group=offer.response_rank_group;
        } else if (schedule.program_proxy_groups>1) {
            group=waitlist_age_band(registration_age(offer.listing,c));
        }
        return &schedule.program_proxy[(c.center+1)*schedule.program_proxy_groups+group][cell];
    }

    double phase_response_probability(int index,const Offer& offer,double baseline) const {
        const auto& fit=*schedule.phase_response_age;
        const auto& a=allocations[index];
        const auto& d=donor(index);
        const auto& listing=registrations[offer.listing];
        const auto& birth_windows=schedule.listings[offer.listing].score_birthdays;
        const auto age_at_listing=registration_age(offer.listing,candidate(offer.listing));
        const double candidate_age=birth_windows ? 18+(a.opened_at-(*birth_windows)[1])/(365.25*day)
            : age_at_listing>=0 ? age_at_listing+std::max<Time>(0,a.opened_at-listing.listed_at)/(365.25*day)
            : std::numeric_limits<double>::quiet_NaN();
        const double donor_age=d.age_months>=0 ? d.age_months/12 : std::numeric_limits<double>::quiet_NaN();
        const double rank=std::log1p(offer.rank);
        const double remaining=offer.response_rank_group>phase_response_rank_limits.size();
        const double p=std::clamp(baseline,1e-8,1-1e-8);
        const int supply=sides(index);
        const std::array values{std::log1p(offer.distance),d.kdpi,double(d.dcd),
            double((supply&1)+((supply&2)!=0)),remaining,rank,
            remaining*rank,remaining*d.kdpi,std::log(p/(1-p)),donor_age,candidate_age,
            std::abs(donor_age-candidate_age)};
        static_assert(values.size()==std::tuple_size_v<decltype(fit.features)>);
        double log_odds=fit.intercept;
        for (std::size_t i=0;i<values.size();++i) {
            const auto& [coefficient,median,missing]=fit.features[i];
            log_odds+=std::isfinite(values[i]) ? coefficient*values[i] : coefficient*median+missing;
        }
        return 1/(1+std::exp(-log_odds));
    }

    double base_program_call_probability(int index,const Offer& o) const {
        const auto* recorded=recorded_responses(index,o);
        return recorded ? recorded->proceeded : data.probability(donor(index),o.rank,o.distance).primary_yes;
    }

    bool modeled_program_call(int index,const Offer& o,const PrimaryOffer& primary,int side,Time reply_at) const {
        if (!primary.passed_initial_interest) return false;
        const auto& a=allocations[index];
        double chance=base_program_call_probability(index,o);
        if (schedule.phase_response_age && o.response_rank_group>0)
            chance=phase_response_probability(index,o,chance);
        double adjustment = policy.primary_odds*primary.response_odds;
        const bool pair=paired_offer(a,o);
        const bool as_recorded=schedule.remaining_phase_rates_as_recorded &&
            o.response_rank_group>phase_response_rank_limits.size();
        if (!as_recorded && (a.difficult_sides & (pair ? 3 : 1<<side)))
            adjustment*=primary.difficulty_odds.value_or(policy.hard_odds);
        chance=odds(chance,adjustment);
        if (a.donor_program_odds!=1 && !pair && !o.out_of_sequence && o.combined==CompanionOrgan::none)
            chance=odds(chance,a.donor_program_odds);
        if (!schedule.primary_clamp_odds.empty()) {
            const Time clamp=schedule.arrivals[donor_id(index)].clamp;
            const Time cold=std::max<Time>(0,reply_at-clamp);
            const Time band_time=reply_at<clamp ? -1 : cold;
            const auto& bands=schedule.clamp_odds_for(donor(index).kdpi).bands;
            const auto next=std::ranges::upper_bound(bands,band_time,{},&std::pair<Time,double>::first);
            chance=odds(chance,std::prev(next)->second);
        }
        return draw(offer_key(index,o,105))<chance;
    }

    double remaining_kidney_response_odds(int index,const Offer& offer) const {
        if (!schedule.remaining_kidney_odds || offer.rank<2 || offer.rank>remaining_kidney_rank_limits.back())
            return 1.;
        const auto group=std::lower_bound(remaining_kidney_rank_limits.begin(),remaining_kidney_rank_limits.end(),offer.rank)
            -remaining_kidney_rank_limits.begin();
        const auto& d=donor(index);
        const int cell=4*(d.kdpi>85)+2*d.dcd+(offer.distance>250);
        return (*schedule.remaining_kidney_odds)[group][cell];
    }

    std::array<double,2> ranked_program_odds(int index,const Offer& offer) const {
        const auto& groups=schedule.program_rank_odds;
        const auto group=std::ranges::lower_bound(groups,donor(index).kdpi,{},&RankOddsByQuality::maximum_kdpi);
        const auto& multiplier=(group==groups.end() ? groups.back() : *group).multiplier;
        if (!schedule.program_rank_transition) return multiplier[offer.rank>=schedule.deep_program_rank];
        const auto [first,last]=*schedule.program_rank_transition;
        if (offer.rank<=first) return multiplier[0];
        if (offer.rank>=last) return multiplier[1];
        const double weight=std::log(double(offer.rank)/first)/std::log(double(last)/first);
        std::array<double,2> odds_by_phase{};
        for (std::size_t phase=0;phase<odds_by_phase.size();++phase) {
            const double shallow=multiplier[0][phase], deep=multiplier[1][phase];
            odds_by_phase[phase]=shallow==deep ? shallow : std::exp(std::lerp(std::log(shallow),std::log(deep),weight));
        }
        return odds_by_phase;
    }

    struct GroupedRefusal { const char* event; const char* detail; };

    std::optional<GroupedRefusal> grouped_refusal(int index,int position,bool reused) const {
        const auto& run=allocations[index];
        const auto& offer=run.ranks[position];
        if (position==run.out_of_sequence_target || offer.status!=Status::provisional ||
            offer.dual || offer.combined!=CompanionOrgan::none || offer.out_of_sequence ||
            offer.program_decision>=0 || !available(offer.listing))
            return std::nullopt;
        // Use an upper bound across the two side states, rank phases and clamp bands.
        double adjustment=policy.primary_odds*std::max(1.,remaining_kidney_response_odds(index,offer));
        if (!schedule.program_rank_odds.empty()) {
            const auto by_phase=ranked_program_odds(index,offer);
            adjustment*=std::max(by_phase[0],by_phase[1]);
        }
        if (!std::isfinite(adjustment)) return std::nullopt;
        const double base=base_program_call_probability(index,offer);
        const auto upper_chance=[&](double factor) {
            double chance=odds(base,factor);
            if (run.donor_program_odds!=1) chance=odds(chance,run.donor_program_odds);
            return schedule.primary_clamp_odds.empty() ? chance :
                odds(chance,schedule.clamp_odds_for(donor(index).kdpi).upper_multiplier);
        };
        const double choice=draw(offer_key(index,offer,105));
        const bool needs_side_bound=choice<upper_chance(adjustment);
        const char* event=reused ? "reused_grouped_no" : "grouped_no";
        const char* detail=reused ? "reused_grouped_provisional_refusal" : "grouped_provisional_refusal";
        if (needs_side_bound) {
            double penalty=policy.hard_odds;
            const int recovered=sides(index);
            const int quality=kdpi_group(donor(index).kdpi);
            if (schedule.group_when_all_sides_difficult && recovered && (run.difficult_sides&recovered)==recovered) {
                // No easier side can come back to this list. Allow every possible review phase.
                if (offer.rank>500) {
                    if (schedule.deep_first_difficulty_odds)
                        penalty=std::max(penalty,(*schedule.deep_first_difficulty_odds)[quality]);
                    if (schedule.deep_remaining_difficulty_odds)
                        penalty=std::max(penalty,(*schedule.deep_remaining_difficulty_odds)[quality]);
                }
                event="all_difficult_grouped_no";
                detail="all_difficult_grouped_provisional_refusal";
            } else {
                if (!schedule.group_after_mate_placement) return std::nullopt;
                const int side=run.slots[0]==Slot::placed ? 1 : 0;
                if (run.slots[1-side]!=Slot::placed || run.slots[side]!=Slot::open ||
                    !(run.difficult_sides&(1<<side)) || (offer.refused_sides&(1<<side))) return std::nullopt;
                // A transplanted mate cannot return to this list as an easier offer.
                if (schedule.deep_remaining_difficulty_odds && offer.rank>500)
                    penalty=(*schedule.deep_remaining_difficulty_odds)[quality];
                event="placed_mate_grouped_no";
                detail="placed_mate_grouped_provisional_refusal";
            }
            if (!(penalty>0 && penalty<1) || choice<upper_chance(adjustment*penalty)) return std::nullopt;
        }
        return GroupedRefusal{event,detail};
    }

    void close_grouped_offer(int index,int position,GroupedRefusal refusal) {
        auto& run=allocations[index];
        auto& offer=run.ranks[position];
        stage(run,offer,Status::no,ProvisionalClosure::grouped_refusal);
        record_original_offer_event(out.final_responses,index,offer,refusal.event);
        log(index,offer,refusal.detail);
    }

    bool close_grouped_refusal(int index,int position,bool reused) {
        const auto refusal=grouped_refusal(index,position,reused);
        if (!refusal) return false;
        close_grouped_offer(index,position,*refusal);
        return true;
    }

    void clear_program_contact(int index,int contact) {
        const auto& run=allocations[index];
        if (now>=run.expiry || open_offer_units(run)==0) return;
        std::vector<int> refused;
        for (int position:run.contacts[contact].rows)
            if (grouped_refusal(index,position,false)) refused.push_back(position);
        if (refused.size()<2) return;
        for (int position:refused)
            close_grouped_offer(index,position,{"timed_program_no","timed_program_provisional_refusal"});
        add(now,Kind::advance,index);
    }

    bool reuse_program_refusal(int index,int position) {
        const auto& run=allocations[index];
        if (!run.earliest_program_refusal) return false;
        const int program=candidate(run.ranks[position].listing).center;
        const auto previous=run.earliest_program_refusal->find(program);
        return previous!=run.earliest_program_refusal->end() && position>previous->second &&
            close_grouped_refusal(index,position,true);
    }

    void group_program_refusal(int index,int position) {
        if (!schedule.group_provisional_refusals || schedule.program_proxy_by_rank)
            return;
        auto& run=allocations[index];
        const auto& refused=run.ranks[position];
        const int program=candidate(refused.listing).center;
        if (run.restored || run.source_donor>=0 || paired_offer(run,refused) ||
            refused.combined!=CompanionOrgan::none || refused.out_of_sequence || refused.program_decision>=0 ||
            schedule.clinical.applies(DecisionStage::program,program))
            return;
        if (schedule.reuse_program_refusal_screen && schedule.program_proxy.empty()) {
            if (!run.earliest_program_refusal)
                run.earliest_program_refusal=std::make_unique<std::unordered_map<int,int>>();
            auto [prior,_]=run.earliest_program_refusal->emplace(program,position);
            prior->second=std::min(prior->second,position);
        }
        for (int next:run.provisional_positions) {
            if (next>position && candidate(run.ranks[next].listing).center==program)
                close_grouped_refusal(index,next,false);
        }
    }

    void program_reply(int index,int j) {
        auto& a=allocations[index];
        auto* active=find_primary(a,j);
        if (!active) return;
        auto& o=a.ranks[j];
        auto& primary=*active;
        const int side=primary.side;
        save_primary_work(index,primary,now,"program_reply");
        release_primary_team(primary);
        const auto program_agrees=[&](int offered) {
            return o.program_decision>=0 ? o.program_decision!=0 : modeled_program_call(index,o,primary,offered,now);
        };
        if (primary.offered_sides && !primary.program_proceeded) {
            for (int offered=0;offered<2;++offered)
                if ((primary.offered_sides&(1<<offered)) && free_for_recipient(a,o,offered) && program_agrees(offered))
                    primary.accepted_sides|=1<<offered;
            if (primary.accepted_sides && !(primary.accepted_sides&(1<<side)))
                primary.side=1-side;
        }
        const bool calls=primary.program_proceeded || (!primary.accelerated_refusal &&
            (primary.offered_sides ? primary.accepted_sides!=0 : program_agrees(side)));
        if (!registrations[o.listing].active || !calls) {
            if (registrations[o.listing].active) {
                record_original_offer_event(out.final_responses,index,o,"program_no");
                if (!primary.offered_sides) group_program_refusal(index,j);
                decline(index,j,primary,PrimaryOutcome::program_refused,"program_declined_primary");
            } else decline(index,j,primary,PrimaryOutcome::candidate_unavailable,"patient_unavailable");
            return;
        }
        Time deadline=primary.deadline;
        if (now>=deadline) return;
        if (primary.deadline_order) {
            queue.push({deadline,Kind::primary_deadline,index,j,*primary.deadline_order});
            primary.deadline_order.reset();
            --unqueued_primary_deadlines;
        }
        if (!available(o.listing)) {
            primary.program_proceeded=true;
            defer_until_hold_ends(index,j,WaitForHold::program_ready);
            return;
        }
        ++a.patients;
        ++a.actionable_offers;
        if (!primary.patient_reached) record_original_offer_event(out.final_responses,index,o,"patient_called");
        if (!primary.patient_reached && primary.outcome_group>=0)
            ++primary_rank_outcomes[primary.outcome_group].patient_called;
        primary.patient_reached=true;
        const bool pair=paired_offer(a,o);
        record_kidney_progress(index,primary.side,KidneyProgress::actionable,pair);
        if (a.first_actionable_at<0) a.first_actionable_at=now;
        if (focal_person<0) focal_person=person(o.listing);
        log(index,o,"patient_called");
        record_rank_reach(index,o,RankReach::patient);
        log(index,o,"actionable_patient_offer");
        mark_entrant(index,o.listing,EntrantProgress::patient_called);
        save_forecast_offer(index,a,primary.side,o,deadline);
        if (is_focal(o.listing)) {
            double kdpi=donor(index).kdpi;
            int offered_side=pair ? 2 : primary.side;
            if (first_call<0) {
                first_call=now;
                first_kdpi=kdpi;
                first_call_donor=donor_id(index);
                first_call_side=offered_side;
            } else if (donor_id(index)!=first_call_donor || offered_side!=first_call_side) {
                if (next_call<0) { next_call=now; next_kdpi=kdpi; }
                best_later_kdpi=best_later_kdpi<0 ? kdpi : std::min(best_later_kdpi,kdpi);
            }
        }
        auto lag=primary_lag(index,o,true);
        if (lag && now+*lag<=deadline) add(now+*lag,Kind::patient_reply,index,j);
    }
    void patient_reply(int index,int j,bool is_index_decision=false) {
        auto& a=allocations[index];
        auto* primary=find_primary(a,j);
        if (!primary) return;
        auto& o=a.ranks[j];
        if (!registrations[o.listing].active) { decline(index,j,*primary,PrimaryOutcome::candidate_unavailable,"patient_unavailable"); return; }
        bool accept=o.patient_decision>0;
        if (o.patient_decision<0 && !is_index_decision) {
            const auto* recorded=recorded_responses(index,o);
            double chance=recorded ? recorded->patient_acceptance.value_or(policy.patient_acceptance) : policy.patient_acceptance;
            accept=draw(offer_key(index,o,107))<chance;
        }
        if (focal_rule && is_focal(o.listing)) {
            const Donor* current = schedule.forecast.has_offer() ? &donor(0) : nullptr;
            accept=is_index_decision ? focal_rule->accept_index : focal_rule->accepts(now,current,donor(index),o.distance,accept);
        } else if (is_focal(o.listing) && first_focal_reply) {
            if (policy.focal_action) accept=policy.focal_action==1;
            first_focal_reply=false;
        }
        if (!accept) {
            record_original_offer_event(out.final_responses,index,o,"patient_no");
            decline(index,j,*primary,PrimaryOutcome::patient_declined,"patient_declined");
            return;
        }
        if (primary->offered_sides) {
            primary->batch_consent=true;
            return;
        }
        const auto ready=schedule.arrivals[donor_id(index)].commitment_ready;
        if (ready && now<*ready && !a.restored && a.source_donor<0 && !paired_offer(a,o) &&
                !o.out_of_sequence && o.combined==CompanionOrgan::none) {
            // Consent has met the response deadline. The kidney remains under primary
            // review until donor confirmation or allocation expiry.
            primary->deadline=a.expiry;
            record_original_offer_event(out.final_responses,index,o,"pending_confirmation");
            log(index,o,"patient_consented_pending_confirmation");
            if (*ready<a.expiry) add(*ready,Kind::resume_acceptance,index,j);
            return;
        }
        accept_patient(index,j,primary->side);
    }

    void accept_patient(int index,int j,int side) {
        auto& a=allocations[index];
        auto& o=a.ranks[j];
        if (!kidney_eligible(o.listing,o.combined)) { decline(index,j,side,PrimaryOutcome::candidate_unavailable,"patient_unavailable"); return; }
        if (people[person(o.listing)].busy()) {
            defer_until_hold_ends(index,j,WaitForHold::patient_ready);
            return;
        }
        const bool pair=paired_offer(a,o);
        if (pair && (side!=0 || !both_open(a) || a.primary[1].position>=0))
            throw std::logic_error("A paired acceptance needs both recovered kidneys");
        if (out.first_acceptance_frontier.is_open() && !a.restored && a.source_donor<0 && a.first_acceptance_at<0 &&
            !a.rescue && !pair && !o.dual && o.combined==CompanionOrgan::none) {
            auto& frontier=a.first_acceptance_frontier;
            frontier.accepted_rank=o.rank;
            for (int earlier=0;earlier<j;++earlier) {
                const auto& row=a.ranks[earlier];
                if (row.rank>=o.rank || person(row.listing)==person(o.listing) || row.dual ||
                    row.combined!=CompanionOrgan::none || !registrations[row.listing].active ||
                    !(row.status==Status::primary || can_reach_primary(row.status))) continue;
                if (people[person(row.listing)].busy()) ++frontier.higher_held_elsewhere;
                else if (row.status==Status::provisional) ++frontier.higher_provisional;
                else if (row.status==Status::primary) ++frontier.higher_primary;
                else if (row.status==Status::awaiting) ++frontier.higher_awaiting;
                else if (row.status==Status::not_sent) ++frontier.higher_unnotified;
            }
        }
        stage(a,o,Status::hold);
        remember_hold(index,side,o.listing);
        a.slots[side]=Slot::held;
        if (pair) a.slots[1]=Slot::held;
        a.holds[side]=j;
        a.accepted_at[side]=now;
        if ((schedule.remaining_program_relation_odds || schedule.remaining_kidney_confirmation) &&
            !pair && o.combined==CompanionOrgan::none)
            a.accepted_program[side]=candidate(o.listing).center;
        record_kidney_progress(index,side,KidneyProgress::accepted,pair);
        record_rank_reach(index,o,RankReach::accepted);
        record_original_offer_event(out.final_responses,index,o,"accepted");
        if (o.combined==CompanionOrgan::none) {
            auto& primary=*find_primary(a,j);
            primary.side=side;
            clear_primary(index,primary,PrimaryOutcome::accepted);
        }
        if (a.first_acceptance_at<0) a.first_acceptance_at=now;
        // Notices and provisional replies can proceed before the next primary opens.
        if (!pair && sides(index)==3 && uses_remaining_kidney_review_delay(a)) {
            auto wake=[&](Time delay) {
                if (delay>0 && delay<a.expiry-now) add(now+delay,Kind::advance,index);
            };
            if (schedule.remaining_kidney_confirmation) {
                if (a.first_acceptance_at==now && a.accepted_program[side]>=0) {
                    const auto [same,different]=remaining_confirmation_delays(index,side);
                    wake(same);
                    if (different!=same) wake(different);
                }
            } else wake(schedule.remaining_kidney_review_delay);
        }
        log(index,o,o.combined==CompanionOrgan::none ? "accepted_pending_final_checks" : "combined_kidney_accepted");
        if (o.combined==CompanionOrgan::none) mark_entrant(index,o.listing,EntrantProgress::accepted);
        Time lag=1+static_cast<Time>(draw(offer_key(index,o,108))*2*policy.crossmatch);
        if (schedule.post_acceptance_clock.active()) {
            schedule_accepted_kidney(index,j,side,lag);
        } else {
            auto cold=data.transplant_delay[mix(offer_key(index,o,111))%samples];
            Time surgery=std::max(now+lag,schedule.arrivals[donor_id(index)].clamp+cold);
            add(surgery,Kind::crossmatch_done,index,j);
        }
        advance_donor(index);
    }
    bool first_focal_reply=true;

    void schedule_accepted_kidney(int run,int position,int side,Time preparation) {
        auto& match=allocations[run];
        const auto& offer=match.ranks[position];
        const int root=donor_id(run);
        const Time clamp=schedule.arrivals[root].clamp;
        const int profile=current_profile(offer.listing);
        const auto& destination=data.candidates[profile];
        const auto random=offer_key(run,offer,111);
        const auto& initial_origin=schedule.arrivals[root].kidney_transport_origin;
        auto plan_transport = [&](int kidney) {
            const auto& handoff=kidney_handoffs[root][kidney];
            const auto* origin=handoff.destination_profile>=0 ? &data.candidates[handoff.destination_profile] : nullptr;
            const bool at_same_hospital=origin && origin->center==destination.center;
            const Location start=origin ? origin->location : initial_origin.value_or(donor(run).location);
            const int distance=static_cast<int>(nautical_miles(start,destination.location));
            const Time departure=at_same_hospital ? handoff.available_at : std::max({now,clamp,handoff.available_at});
            const auto delay=schedule.post_acceptance_clock.sample(distance,departure-clamp,random);
            const Time check_in=at_same_hospital ? handoff.available_at : departure+delay.to_check_in;
            match.accepted_clocks[kidney]={departure,check_in,0,profile};
            auto& clock=match.accepted_clocks[kidney];
            clock.transport_distance_nm=at_same_hospital ? 0 : distance;
            clock.transport_origin=at_same_hospital ? KidneyTransportOrigin::same_hospital :
                origin ? KidneyTransportOrigin::handoff :
                initial_origin ? KidneyTransportOrigin::supplied : KidneyTransportOrigin::archive;
            return delay.after_check_in;
        };
        Time recipient_preparation=plan_transport(side);
        Time check_in=match.accepted_clocks[side].check_in;
        const bool pair=paired_offer(match,offer);
        if (pair) {
            const auto other_preparation=plan_transport(1);
            if (match.accepted_clocks[1].check_in>check_in) {
                check_in=match.accepted_clocks[1].check_in;
                recipient_preparation=other_preparation;
            }
        }
        const Time final_check=std::max(now+preparation,check_in);
        match.accepted_clocks[side].final_check=final_check;
        if (pair) match.accepted_clocks[1].final_check=final_check;
        add(final_check,Kind::post_acceptance_check,run,position);
        add(std::max(final_check,std::max(now,check_in)+recipient_preparation),Kind::crossmatch_done,run,position);
    }

    void check_accepted_kidney(int run,int position) {
        auto& match=allocations[run];
        int side=held_side(match,position);
        if (side<0) return;
        if (auto* review=pending_hepatitis_review(run,side)) {
            review->check_due=true;
            return;
        }
        const auto& offer=match.ranks[position];
        auto& clock=match.accepted_clocks[side];
        clock.final_check=now;
        if (paired_offer(match,offer) && !match.split_released_kidneys) match.accepted_clocks[1].final_check=now;
        const bool failed=clock.recorded_final_check<0 ? final_check_failed(run,offer) : !clock.recorded_final_check;
        if (!kidney_eligible(offer.listing,offer.combined) || failed) {
            release_held(run,side,HoldRelease::final_checks);
        } else {
            clock.final_check_passed=true;
            if (paired_offer(match,offer) && !match.split_released_kidneys)
                match.accepted_clocks[1].final_check_passed=true;
            log(run,offer,"final_checks_passed");
            split_accepted_pair(run,position);
        }
    }

    bool final_check_failed(int run,const Offer& offer) const {
        return draw(offer_key(run,offer,109))<std::min(1.,data.release_rate*policy.release_scale);
    }

    void remember_hold(int run,int side,int listing) {
        auto& recipient=people[person(listing)];
        if (recipient.busy()) throw std::logic_error("A patient accepted two kidneys");
        recipient.hold_run=run;
        recipient.hold_side=side;
        if (is_focal(listing)) save_focal_status();
    }

    HepatitisReview* pending_hepatitis_review(int run,int side) {
        if (hepatitis_reviews.empty()) return nullptr;
        auto review=hepatitis_reviews.find({run,side});
        return review!=hepatitis_reviews.end() && review->second.pending ? &review->second : nullptr;
    }

    void discard_hepatitis_match(int run,int side) {
        if (hepatitis_reviews.empty()) return;
        auto review=hepatitis_reviews.find({run,side});
        if (review==hepatitis_reviews.end()) return;
        finish(review->second.draft);
        hepatitis_reviews.erase(review);
    }

    void clear_hold(int run,int side) {
        discard_hepatitis_match(run,side);
        auto& a=allocations[run];
        int listing=a.ranks[a.holds[side]].listing;
        auto& recipient=people[person(listing)];
        recipient.hold_run=recipient.hold_side=-1;
        a.holds[side]=-1;
        a.restored_pair_hold=false;
        if (is_focal(listing)) save_focal_status();
    }

    void remember_kidney_handoff(int original,int side,const AcceptedKidneyClock& clock) {
        if (clock.active() && clock.departure<=now)
            kidney_handoffs[original][side]={clock.check_in,clock.destination_profile,now<clock.check_in};
    }

    void split_accepted_pair(int index,int position) {
        auto& a=allocations[index];
        if (policy.paired_kidney_split==PairSplit::keep_together || a.split_released_kidneys ||
            !paired_offer(a,a.ranks[position])) return;
        discard_hepatitis_match(index,0);
        auto& offer=a.ranks[position];
        int listing=offer.listing;
        int recipient=person(listing);
        int original=donor_id(index);
        const auto& clock=a.accepted_clocks[0];
        int profile=clock.destination_profile>=0 ? clock.destination_profile : current_profile(listing);
        Location hospital=data.candidates[profile].location;
        int retained=-1;
        if (policy.paired_kidney_split==PairSplit::retain_left) retained=0;
        if (policy.paired_kidney_split==PairSplit::retain_right) retained=1;
        a.split_released_kidneys=retained<0 ? 2 : 1;
        ++a.releases;
        log(index,offer,retained<0 ? "surgeon_split_release_both" :
                         retained==0 ? "surgeon_split_retain_left" : "surgeon_split_retain_right");
        if (retained<0) {
            clear_hold(index,0);
            stage(a,offer,Status::no);
            wake_after_hold(recipient);
        } else if (retained==1) {
            a.holds[1]=position;
            a.holds[0]=-1;
            people[recipient].hold_side=1;
            a.accepted_at[1]=a.accepted_at[0];
        }
        for (int side=0;side<2;++side) {
            if (side==retained) continue;
            remember_kidney_handoff(original,side,a.accepted_clocks[side]);
            a.accepted_clocks[side]={};
            // Let both releases be visible before any scheduled review can start.
            a.slots[side]=now<a.expiry ? Slot::open : Slot::expired;
        }
        if (now<a.expiry) {
            for (int side=0;side<2;++side) {
                if (side==retained) continue;
                auto previous_failures=failed_holders.find({original,side});
                reopen_from_hospital(index,original,1<<side,hospital,
                    previous_failures==failed_holders.end() ? nullptr : &previous_failures->second);
            }
        } else if (retained<0) {
            finish(index);
        }
    }

    void release_held(int index,int side,HoldRelease reason,const DocumentedKidneyRelease* documented=nullptr) {
        auto& a=allocations[index];
        auto& o=a.ranks[a.holds[side]];
        const bool pair=paired_offer(a,o) && !a.split_released_kidneys;
        const bool held_at_start=a.restored_pair_hold;
        const bool documented_rerun=documented && (documented->released_match || a.split_released_kidneys);
        const bool hla=documented && documented->cause==DocumentedReleaseCause::hla;
        if (reason==HoldRelease::positive_hiv_result || documented_rerun) discard_hepatitis_match(index,side);
        int hepatitis_match=-1;
        if (auto review=hepatitis_reviews.find({index,side});review!=hepatitis_reviews.end()) {
            hepatitis_match=review->second.draft;
            hepatitis_reviews.erase(review);
        }
        clear_hold(index,side);
        wake_after_hold(person(o.listing));
        stage(a,o,Status::no);
        ++a.releases;
        a.combined_releases+=o.combined!=CompanionOrgan::none;
        if (reason==HoldRelease::recipient_exit) ++a.releases_after_exit;
        else if (reason==HoldRelease::registration_closed) ++a.releases_after_registration_closed;
        else if (reason==HoldRelease::final_checks) ++a.releases_at_final_check;
        log(index,o,"kidney_released");
        int original=donor_id(index);
        if (documented) {
            const int cancelled_person=person(o.listing);
            failed_holders[{original,side}].insert(cancelled_person);
            if (pair) failed_holders[{original,1}].insert(cancelled_person);
        }
        auto& clock=a.accepted_clocks[side];
        const bool staged=clock.active();
        const auto hospital=clock.destination_profile>=0 ? data.candidates[clock.destination_profile].location
                                                         : candidate(o.listing).location;
        remember_kidney_handoff(original,side,clock);
        if (pair) {
            remember_kidney_handoff(original,1,a.accepted_clocks[1]);
            a.accepted_clocks[1]={};
        }
        clock={};
        if (reason==HoldRelease::positive_hiv_result) {
            a.slots[side]=now<a.expiry ? Slot::open : Slot::expired;
            if (pair) a.slots[1]=a.slots[side];
            if (num(a,Slot::open)+num(a,Slot::held)==0) finish(index);
            return;
        }
        if ((staged || held_at_start || a.split_released_kidneys || hepatitis_match>=0 || documented ||
             (schedule.rescue_calibration && a.rescue)) && now>=a.expiry) {
            if (documented)
                trace_release_route(index,hla ? "hla_release_allocation_stopped" : "kidney_test_release_allocation_stopped");
            a.slots[side]=Slot::expired;
            if (pair) a.slots[1]=Slot::expired;
            if (hepatitis_match>=0) finish(hepatitis_match);
            if (num(a,Slot::open)+num(a,Slot::held)==0) finish(index);
            return;
        }
        if (hepatitis_match>=0) {
            if (documented)
                trace_release_route(index,hla ? "hla_release_updated_infection_match" : "kidney_test_release_updated_infection_match");
            start_result_match(hepatitis_match);
            advance_donor(index);
            return;
        }
        if (o.combined==CompanionOrgan::pancreas && a.remaining_pancreas_match && now<a.expiry) {
            ++a.joint_kidney_pancreas_releases;
            failed_holders[{original,side}].insert(person(o.listing));
            const int resumed=move_released_kidneys(index,original,1<<side);
            auto& next=allocations[resumed];
            next.joint_release_hospital=hospital;
            next.combined_blocks_kidney=true;
            next.primary_tried[side]=true;
            next.isolated_pancreas_tried=a.isolated_pancreas_tried;
            next.live_combined_candidates=std::move(a.remaining_pancreas_match);
            next.combined_candidates=next.live_combined_candidates.get();
            next.combined_order.resize(next.combined_candidates->size());
            std::iota(next.combined_order.begin(),next.combined_order.end(),0);
            if (num(a,Slot::open)+num(a,Slot::held)==0) finish(index);
            add(next.expiry,Kind::expire,resumed);
            next_combined_offer(resumed);
            if (!a.finished) add(now,Kind::advance,index);
            return;
        }
        if (a.combined_blocks_kidney) {
            a.slots[side]=Slot::open;
            return;
        }
        if ((a.split_released_kidneys || documented_rerun ||
             (!documented && policy.released_kidney_match_probability>0)) && now<a.expiry) {
            auto& rejected=failed_holders[{original,side}];
            rejected.insert(person(o.listing));
            if (pair) failed_holders[{original,1}].insert(person(o.listing));
            if (a.split_released_kidneys || documented_rerun ||
                draw(allocation_key(index,o.listing,210))<policy.released_kidney_match_probability) {
                const auto typing=hla ? std::optional<int>{documented->typing_profile} : std::nullopt;
                if (documented && !hla) trace_release_route(index,"kidney_test_release_new_match");
                if (pair) {
                    auto excluded=rejected;
                    const auto& other=failed_holders.at({original,1});
                    excluded.insert(other.begin(),other.end());
                    request_released_kidney_assistance(index,o,3,true);
                    reopen_from_hospital(index,original,3,hospital,&excluded,typing);
                } else {
                    request_released_kidney_assistance(index,o,1<<side,true);
                    reopen_from_hospital(index,original,1<<side,hospital,&rejected,typing);
                }
                return;
            }
        }
        if (now<a.expiry) request_released_kidney_assistance(index,o,pair ? 3 : 1<<side,false);
        a.slots[side]=Slot::open;
        if (pair) a.slots[1]=Slot::open;
        if (documented) {
            const int cancelled_person=person(o.listing);
            for (auto& entry:a.ranks) {
                if (person(entry.listing)==cancelled_person && can_reach_primary(entry.status))
                    stage(a,entry,Status::no);
            }
            trace_release_route(index,hla ? "hla_release_continued_match" : "kidney_test_release_continued_match");
        }
        if (o.combined!=CompanionOrgan::none && !a.kidney_only_list_started) {
            a.kidney_only_list_started=true;
            a.opened_at=now;
            a.front=a.cursor=a.ranks.size();
            std::unordered_set<int> excluded{person(o.listing)};
            rank_run(index,donor(index).allocation_origin(),&excluded,"ranked_after_combined");
            start_notices(index,false);
            return;
        }
        advance_donor(index);
        if (schedule.outreach_continuation.empty()) reschedule(index,now);
    }

    void log_released_assistance(int index,const char* event,int sides,int rank) {
        out.released_kidney_assistance << policy.name << ',' << donor_id(index) << ',' << index << ',' << now << ','
                                      << event << ',' << sides << ',' << rank << '\n';
    }

    void request_released_kidney_assistance(int index,const Offer& holder,int sides,bool new_match) {
        if (policy.released_kidney_assistance_probability==0 || holder.combined!=CompanionOrgan::none) return;
        auto& run=allocations[index];
        int new_sides=sides&~run.released_assisted_sides;
        if (!new_sides || draw(offer_key(index,holder,977+sides))>=policy.released_kidney_assistance_probability) return;
        run.released_assisted_sides|=new_sides;
        ++run.organ_center_requests;
        log_released_assistance(index,new_match ? "refer_released_match" : "refer_original_match",new_sides,holder.rank);
        log(index,holder,"released_kidney_assistance_requested");
    }

    int prepare_followup_match(int previous,int original,int released_sides) {
        auto& source=allocations[previous];
        int index=static_cast<int>(allocations.size());
        auto& released=allocations.emplace_back();
        released.source_donor=original;
        released.released_sides=released_sides;
        released.previous_run=previous;
        released.edition=source.edition+1;
        released.typing_profile=source.typing_profile;
        released.en_bloc=source.en_bloc && released_sides==3;
        released.opened_at=released.ready=now;
        released.expiry=source.expiry;
        released.donor_interest_odds=source.donor_interest_odds;
        released.donor_program_odds=source.donor_program_odds;
        released.difficult_sides=source.difficult_sides & released_sides;
        for (int side=0;side<2;++side) {
            if (released_sides & (1<<side)) released.slots[side]=Slot::open;
        }
        return index;
    }

    void transfer_sides(int index) {
        auto& next=allocations[index];
        auto& source=allocations[next.previous_run];
        next.released_assisted_sides=source.released_assisted_sides&next.released_sides;
        source.released_assisted_sides&=~next.released_sides;
        for (int side=0;side<2;++side) {
            if (!(next.released_sides & (1<<side))) continue;
            source.slots[side]=Slot::moved_to_new_match;
            allocations[next.source_donor].released_runs[side]=index;
        }
    }

    int move_released_kidneys(int previous,int original,int released_sides) {
        const int index=prepare_followup_match(previous,original,released_sides);
        transfer_sides(index);
        return index;
    }

    void reopen_from_hospital(int previous,int original,int released_sides,Location location,
                              const std::unordered_set<int>* excluded=nullptr,std::optional<int> typing=std::nullopt) {
        const int index=move_released_kidneys(previous,original,released_sides);
        auto& source=allocations[previous];
        if (typing) {
            allocations[index].typing_profile=*typing;
            trace_release_route(index,*typing<0 ? "hla_release_match_donor_lab" : "hla_release_match_recipient_lab");
        }
        rank_run(index,location,excluded);
        start_notices(index);
        if (num(source,Slot::open)+num(source,Slot::held)==0) finish(previous);
        if (!allocations[original].finished && original!=previous) add(now,Kind::advance,original);
        if (!source.finished) add(now,Kind::advance,previous);
    }

    void finalize(int index,int position) {
        auto& a=allocations[index];
        int side=held_side(a,position);
        if (side<0) return;
        if (auto* review=pending_hepatitis_review(index,side)) {
            review->transplant_due=true;
            return;
        }
        auto& o=a.ranks[position];
        int p=person(o.listing);
        bool legacy_checks=!a.accepted_clocks[side].active();
        bool release=legacy_checks && final_check_failed(index,o);
        const auto& final_candidate=candidate(o.listing);
        const auto& d=donor(index);
        const bool lacks_consent=hiv_consent_ineligible(final_candidate,d) ||
            (o.combined!=CompanionOrgan::none && d.kdpi>85 && final_candidate.high_kdpi_consent!=true);
        if (!kidney_eligible(o.listing,o.combined) || people[p].exit!=Exit::waiting || release || lacks_consent) {
            release_held(index,side,HoldRelease::final_checks);
            return;
        }
        if (legacy_checks) {
            split_accepted_pair(index,position);
            side=held_side(a,position);
            if (side<0) return;
        }
        const bool pair=paired_offer(a,o) && !a.split_released_kidneys;
        const auto& clock=a.accepted_clocks[side];
        if (o.combined==CompanionOrgan::pancreas) a.remaining_pancreas_match.reset();
        clear_hold(index,side);
        stage(a,o,Status::placed);
        a.slots[side]=Slot::placed;
        if (pair) a.slots[1]=Slot::placed;
        if (!schedule.kidney_returns.empty() && o.combined==CompanionOrgan::none) schedule_kidney_return(o.listing);
        exit_person(p,Exit::deceased_tx);
        wake_after_hold(p);
        if (a.first_transplant_at<0) a.first_transplant_at=now;
        const auto& c=candidate(o.listing);
        const auto& arrival=schedule.arrivals[donor_id(index)];
        out.transplants << policy.name << ',' << donor_id(index) << ',' << (pair ? "both" : side==0 ? "left":"right") << ',' << p << ','
                        << o.listing << ',' << o.rank << ',' << c.center << ',' << donor(index).kdpi << ',' << kidney_cpra(o.listing,c)
                        << ',' << blood[c.abo] << ',' << registration_age(o.listing,c) << ',' << now-registrations[o.listing].listed_at
                        << ',' << o.distance << ',' << now << ',' << now-arrival.arrival << ',' << now-arrival.clamp
                        << ',' << a.accepted_at[side];
        if (schedule.post_acceptance_clock.active()) {
            out.transplants << ',';
            if (clock.active()) out.transplants << (pair ? std::max(clock.check_in,a.accepted_clocks[1].check_in) : clock.check_in);
            out.transplants << ',';
            if (clock.active()) out.transplants << clock.final_check;
        }
        if (o.combined!=CompanionOrgan::none) ++a.combined_transplants;
        out.transplants << ',' << (pair ? "" : (o.combined!=CompanionOrgan::none || o.opo_selects_side) ? "opo" : "program")
                        << ',' << allocation_route(o.combined);
        if (out.trace_surgery_age) {
            const auto precision=out.transplants.precision(std::numeric_limits<double>::max_digits10);
            out.transplants << ',' << age_at_transplant(o.listing);
            out.transplants.precision(precision);
        }
        out.transplants << '\n';
        if (out.kidney_transport.is_open() && clock.active()) {
            for (int physical=side;physical<=(pair ? 1 : side);++physical) {
                const auto& trip=a.accepted_clocks[physical];
                out.kidney_transport << policy.name << ',' << donor_id(index) << ','
                    << (physical==0 ? "left" : "right") << ',' << o.listing << ',' << now << ','
                    << trip.departure << ',' << trip.check_in << ',' << trip.transport_distance_nm << ','
                    << kidney_transport_origins[static_cast<std::size_t>(trip.transport_origin)] << '\n';
            }
        }
        if (out.placed_notice_order.is_open() && !a.restored && a.source_donor<0 && !pair && sides(index)==3 &&
            o.combined==CompanionOrgan::none) {
            constexpr std::array order{"none","before","after"};
            out.placed_notice_order << policy.name << ',' << index << ',' << o.rank << ','
                                    << a.accepted_at[side] << ',' << order[o.first_notice_order] << '\n';
        }
        log(index,o,"transplant");
        record_rank_reach(index,o,RankReach::transplanted);
        if (o.combined==CompanionOrgan::none) mark_entrant(index,o.listing,EntrantProgress::transplanted);
        if (is_focal(o.listing)) { focal_tx=now; focal_kdpi=donor(index).kdpi; }
        if (num(a,Slot::open)+num(a,Slot::held)==0) finish(index);
        else advance_donor(index);
    }

    void save_day() {
        out.daily << policy.name << ',' << now << ',' << waiting_people << ',' << listed << ',' << active
                  << ',' << initial_people << ',' << new_people << ',' << exits[4] << ',' << exits[2] << ','
                  << exits[1] << ',' << exits[3]+exits[5] << ',' << activations << ',' << inactivations
                  << ',' << registration_closures;
        if (!schedule.kidney_returns.empty()) out.daily << ',' << returning_people;
        if (schedule.medical_exit_rates) out.daily << ',' << exits[5];
        out.daily << '\n';
    }
    void save_kidney_inventory() {
        struct Inventory {
            int awaiting_recovery=0, preclamp_holds=0, open=0, held_without_transport_clock=0,
                awaiting_departure=0, in_transit=0, awaiting_final_checks=0, awaiting_surgery=0,
                transplanted=0, expired=0;
        };
        std::array<Inventory,2> cohorts;
        for (int donor=0;donor<static_cast<int>(schedule.arrivals.size());++donor) {
            const bool opening=donor<schedule.restored_count();
            const auto& times=schedule.arrivals[donor];
            if (!opening && times.arrival>=now) continue;
            auto& counts=cohorts[!opening];
            const auto& original=allocations[donor];
            for (int side=0;side<2;++side) {
                if (!(sides(donor)&(1<<side))) continue;
                const int run=original.released_runs[side]>=0 ? original.released_runs[side] : donor;
                const auto& match=allocations[run];
                const auto slot=match.slots[side];
                if (times.clamp>now) {
                    ++counts.awaiting_recovery;
                    counts.preclamp_holds+=slot==Slot::held;
                } else if (slot==Slot::open) ++counts.open;
                else if (slot==Slot::placed) ++counts.transplanted;
                else if (slot==Slot::expired) ++counts.expired;
                else if (slot==Slot::held) {
                    const auto& clock=match.accepted_clocks[side];
                    if (!clock.active()) ++counts.held_without_transport_clock;
                    else if (now<clock.departure) {
                        const auto& prior_trip=kidney_handoffs[donor][side];
                        if (prior_trip.trip_underway && now<prior_trip.available_at) ++counts.in_transit;
                        else ++counts.awaiting_departure;
                    }
                    else if (now<clock.check_in) ++counts.in_transit;
                    else if (!clock.final_check_passed || pending_hepatitis_review(run,match.holds[side]<0 ? 0 : side))
                        ++counts.awaiting_final_checks;
                    else ++counts.awaiting_surgery;
                } else throw std::logic_error("A recovered kidney has no current inventory state");
            }
        }
        constexpr std::array names{"opening","generated"};
        for (std::size_t i=0;i<cohorts.size();++i) {
            const auto& c=cohorts[i];
            out.kidney_inventory << policy.name << ',' << now << ',' << names[i] << ','
                << c.awaiting_recovery << ',' << c.preclamp_holds << ',' << c.open << ','
                << c.held_without_transport_clock << ',' << c.awaiting_departure << ',' << c.in_transit << ','
                << c.awaiting_final_checks << ',' << c.awaiting_surgery << ',' << c.transplanted << ',' << c.expired << '\n';
        }
    }
    void save_donors() {
        for (int i=0;i<static_cast<int>(schedule.arrivals.size());++i) {
            save_provisional_progress(i,schedule.horizon,false);
            const auto& a=allocations[i];
            const auto& times=schedule.arrivals[i];
            const auto& d=donor(i);
            if (out.rank_reach.is_open() && !a.restored) {
                out.rank_reach << policy.name << ',' << i << ',' << a.list_size;
                for (const int rank:a.highest_stage_rank) out.rank_reach << ',' << rank;
                out.rank_reach << ',' << a.original_kidney_match_at << ',' << a.kidney_match_starts;
                if (out.rank_reach_calendar_days)
                    for (const int rank:a.highest_window_stage_rank) out.rank_reach << ',' << rank;
                out.rank_reach << '\n';
            }
            int supplied=sides(i);
            if (out.notice_progress.is_open() && !a.restored && supplied==3)
                out.notice_progress << policy.name << ',' << i << ',' << a.first_acceptance_at
                                    << ',' << a.notice_count[0] << ',' << a.notice_count[1]
                                    << ',' << a.deepest_notice[0] << ',' << a.deepest_notice[1]
                                    << ',' << a.deepest_primary_after_acceptance
                                    << ',' << a.deepest_patient_call_after_acceptance << '\n';
            int recovered=(supplied&1)+((supplied&2)!=0);
            if (out.first_acceptance_frontier.is_open() && !a.restored && !a.en_bloc && !a.rescue &&
                a.original_kidney_match_at>=0) {
                const auto& frontier=a.first_acceptance_frontier;
                out.first_acceptance_frontier << policy.name << ',' << i << ',' << a.original_kidney_match_at << ','
                    << recovered << ',' << a.first_acceptance_at << ',' << frontier.accepted_rank;
                for (const int rank:frontier.deepest_rank) out.first_acceptance_frontier << ',' << rank;
                out.first_acceptance_frontier << ',' << frontier.higher_provisional << ',' << frontier.higher_primary
                    << ',' << frontier.higher_awaiting << ',' << frontier.higher_unnotified << ','
                    << frontier.higher_held_elsewhere << '\n';
            }
            if (out.kidney_weights.is_open() && !a.restored)
                out.kidney_weights << policy.name << ',' << i << ',' << schedule.kidney_donor_weight(i) << ','
                                   << recovered << ',' << a.en_bloc << ',' << a.list_size << '\n';
            int tx=0, expired=0, remaining=0, new_matches=0, paired_matches=0;
            std::array<bool,2> pending_program{}, pending_patient{};
            AllocationCounts totals=a;
            std::optional<std::unordered_set<int>> programs;
            std::vector<int> counted_released_matches;
            for (int side=0;side<2;++side) {
                int index=a.released_runs[side];
                if ((index>=0)!=(a.slots[side]==Slot::moved_to_new_match))
                    throw std::logic_error("A released kidney has no unique ongoing match");
                Slot status=index>=0 ? allocations[index].slots[side] : a.slots[side];
                const auto& pending=index>=0 ? allocations[index].primary[side] : a.primary[side];
                pending_program[side]=pending.position>=0 && !pending.patient_reached;
                pending_patient[side]=pending.position>=0 && pending.patient_reached;
                if ((status!=Slot::absent)!=static_cast<bool>(supplied&(1<<side)) || status==Slot::moved_to_new_match)
                    throw std::logic_error("A kidney is missing from its current match");
                tx+=status==Slot::placed;
                expired+=status==Slot::expired;
                remaining+=status==Slot::open || status==Slot::held;
                if (out.kidney_progress.is_open() && i>=schedule.restored_count() && status!=Slot::absent) {
                    const char* disposition=status==Slot::placed ? "transplanted" : status==Slot::expired ? "expired" : "in_progress";
                    if (status==Slot::placed && a.furthest[side]!=KidneyProgress::accepted)
                        throw std::logic_error("A generated kidney was placed without a prior acceptance");
                    const char* furthest=a.furthest[side]==KidneyProgress::before_primary && a.program_notices==0
                        ? "before_notice" : kidney_progress_names[static_cast<int>(a.furthest[side])];
                    out.kidney_progress << policy.name << ',' << i << ',' << side << ','
                                        << static_cast<bool>(a.difficult_sides&(1<<side)) << ','
                                        << furthest << ',' << disposition << '\n';
                }
                while (index>=0 && index!=i &&
                       std::find(counted_released_matches.begin(),counted_released_matches.end(),index)==counted_released_matches.end()) {
                    counted_released_matches.push_back(index);
                    const auto& match=allocations[index];
                    if (!programs) programs=a.centers;
                    programs->insert(match.centers.begin(),match.centers.end());
                    new_matches+=!match.restored && match.match_update==MatchUpdate::none &&
                        (!match.joint_release_hospital || match.kidney_only_list_started);
                    paired_matches+=!match.restored && match.match_update==MatchUpdate::none && match.released_sides==3;
                    totals.add_released_match(match);
                    index=match.previous_run;
                }
            }
            if (i>=schedule.restored_count() && out.primary_outcomes.is_open()) {
                for (int side=0;side<2;++side) {
                    if (!(supplied&(1<<side))) continue;
                    out.primary_outcomes << policy.name << ',' << i << ',' << side;
                    for (int count:totals.primary_outcomes[side]) out.primary_outcomes << ',' << count;
                    out.primary_outcomes << ',' << pending_program[side] << ',' << pending_patient[side] << '\n';
                }
            }
            if (out.heart_offers.is_open() && generates_heart_match(i)) {
                out.heart_offers << policy.name << ',' << i << ',' << a.live_heart_ranked << ',' << a.heart_size_excluded
                                 << ',' << a.heart_kidney_at_match;
                for (int count:a.heart_kidney_offer_steps) out.heart_offers << ',' << count;
                out.heart_offers << '\n';
            }
            if (out.rescue_donors.is_open() && a.rescue) {
                const auto& r=*a.rescue;
                out.rescue_donors << policy.name << ',' << i << ',' << r.save.rank << ',' << r.save.batch << ','
                    << r.routed << ',' << r.first_rescue << ',' << r.first_rank << ',' << r.waves << ','
                    << r.rescue_contacts << ',' << r.rescue_max_centers << ',' << r.rescue_max_candidates << ','
                    << r.max_per_center << ',' << r.work_queued << ',' << r.work_started << ',' << r.queue_seconds << ','
                    << r.missed_reviews << ',' << r.started_reviews << ',' << r.unavailable_at_reply << ','
                    << r.tail_bound;
                if (schedule.rescue_calibration)
                    out.rescue_donors << ',' << r.contact_budget << ',' << a.expiry << ','
                                      << (r.waves ? r.opened : -1);
                out.rescue_donors << '\n';
            }
            out.donors << policy.name << ',' << i << ',' << times.arrival << ',' << times.clamp << ','
                       << a.ready << ',' << d.kdpi << ',' << recovered << ',' << tx << ',' << expired << ','
                       << remaining << ',' << d.dcd << ','
                       << ((a.difficult_sides&1)+((a.difficult_sides&2)!=0)) << ','
                       << totals.list_size << ',' << totals.joined_later << ',' << totals.rank_hash << ','
                       << totals.noticed << ',' << totals.program_notices << ',' << (programs ? programs->size() : a.centers.size()) << ','
                       << totals.range_actions << ',' << totals.range_rows << ',' << totals.primaries << ',' << totals.patients << ','
                       << totals.expired_initial << ',' << totals.expired_primary << ',' << totals.releases << ',' << totals.first_primary_at
                       << ',' << totals.first_acceptance_at << ',' << totals.first_transplant_at << ',' << totals.withdrawn_backups
                       << ',' << totals.actionable_offers << ',' << totals.first_actionable_at << ',' << totals.waves << ',' << new_matches
                       << ',' << totals.releases_after_exit << ',' << totals.releases_at_final_check
                       << ',' << totals.holds_at_allocation_stop << ',' << totals.deferred_during_hold
                       << ',' << totals.reconsidered_after_hold << ',' << totals.releases_after_registration_closed
                       << ',' << a.en_bloc << ',' << totals.dual_entries << ',' << totals.dual_primary_calls << ',' << totals.dual_bypasses
                       << ',' << totals.split_released_kidneys << ',' << paired_matches
                       << ',' << totals.organ_center_requests << ',' << totals.national_direct_primaries
                       << ',' << totals.national_assisted_primaries
                       << ',' << totals.kidney_side_selections[0] << ',' << totals.left_kidney_selections[0]
                       << ',' << totals.kidney_side_selections[1] << ',' << totals.left_kidney_selections[1]
                       << ',' << totals.national_minimum_bypasses << ',' << totals.offer_filter_bypasses
                       << ',' << totals.combined_primary_offers << ',' << totals.combined_patient_offers
                       << ',' << totals.combined_acceptances << ',' << totals.combined_transplants
                       << ',' << totals.combined_releases << ',' << times.companion_recovery
                       << ',' << a.live_kidney_pancreas_ranked << ',' << totals.isolated_pancreas_reviews
                       << ',' << totals.pancreas_alone_assignments << ',' << totals.islet_processing_assignments
                       << ',' << totals.isolated_pancreas_assigned_at << ',' << a.initial_pancreas_zero_offers
                       << ',' << a.pancreas_zero_deadline_skips << ',' << a.pancreas_zero_split
                       << ',' << totals.joint_kidney_pancreas_releases << ',' << a.live_heart_ranked
                       << ',' << a.heart_alone_assignments << ',' << a.live_lung_ranked << ',' << times.lung_sides
                       << ',' << a.lung_alone_assignments << ',' << a.lung_kidney_assignments << ','
                       << a.lung_alone_sides << ',' << a.lung_kidney_sides << ',' << a.live_liver_ranked
                       << ',' << a.liver_alone_assignments << ',' << a.liver_kidney_assignments
                       << ',' << a.heart_lung_offers << ',' << a.first_heart_lung_phase << ',' << a.heart_lung_assignments
                       << ',' << a.heart_lung_kidney_assignments << ',' << a.heart_lung_sides
                       << ',' << a.thoracic_liver_offers << ',' << a.thoracic_liver_assignments
                       << ',' << a.thoracic_liver_kidney_assignments << ',' << a.thoracic_liver_mask
                       << ',' << a.thoracic_liver_lung_sides << ',' << a.liver_segment_opo_offers
                       << ',' << a.liver_segment_hospital_offers << ',' << a.liver_segment_alone_assignments
                       << ',' << a.liver_segment_kidney_assignments << '\n';
        }
    }
};

std::vector<Scenario> read_scenarios(const Path& path,const Library& library,const BackupWithdrawals& backups,
                                     const Schedule& schedule) {
    auto scenarios=read(path.parent_path(),path.filename().string().c_str());
    std::vector<Scenario> policies;
    std::set<std::string> names;
    std::string line;
    while (std::getline(scenarios,line)) {
        std::istringstream row(line);
        if ((row >> std::ws).eof()) continue;
        Scenario s{};
        if (!(row >> s.name >> s.first_centers >> s.later_centers >> s.wave_max >> s.cadence >> s.review >>
           s.teams >> s.provisional_target >> s.info_lead >> s.max_cold >> s.max_elapsed >> s.primary_review >>
           s.patient_review >> s.crossmatch >> s.distance_weight >> s.primary_odds >> s.program_range_scale >>
           s.patient_acceptance >> s.release_scale >> s.hard_odds >> s.withdraw_scale >> s.focal_action))
            throw std::runtime_error("Malformed future policy row");
        if (s.name.find_first_of(",\"")!=std::string::npos)
            throw std::runtime_error("Scenario name cannot contain a comma or quote: "+s.name);
        if (!names.insert(s.name).second)
            throw std::runtime_error("Duplicate scenario name: "+s.name);
        if (schedule.forecast.active() && !schedule.forecast.rules.contains(s.name))
            throw std::runtime_error("Missing focal rule for scenario: "+s.name);
        if (!(row >> std::ws).eof() && !(row >> s.max_concurrent_primary_offers))
            throw std::runtime_error("Malformed concurrent primary limit");
        if (!(row >> std::ws).eof() && !(row >> s.released_kidney_match_probability))
            throw std::runtime_error("Malformed released kidney probability");
        if (!(row >> std::ws).eof() && !(row >> s.use_prepared_donor_difficulty))
            throw std::runtime_error("Malformed donor difficulty selection");
        if (!(row >> std::ws).eof()) {
            int split;
            if (!(row >> split) || split<0 || split>3) throw std::runtime_error("Invalid paired kidney split route");
            s.paired_kidney_split=static_cast<PairSplit>(split);
        }
        if (!(row >> std::ws).eof() && (!(row >> s.unaccepted_kidney_update_seconds) ||
            s.unaccepted_kidney_update_seconds<0 || s.unaccepted_kidney_update_seconds>1'000'000))
            throw std::runtime_error("Invalid candidate update window after an unaccepted kidney match");
        if (!(row >> std::ws).eof() && (!(row >> s.released_kidney_assistance_probability) ||
            !std::isfinite(s.released_kidney_assistance_probability) || s.released_kidney_assistance_probability<0 ||
            s.released_kidney_assistance_probability>1))
            throw std::runtime_error("Invalid released kidney assistance probability");
        if (!(row >> std::ws).eof()) {
            int rescue;
            if (!(row>>rescue) || rescue<0 || rescue>static_cast<int>(KidneyRescuePolicy::center_96_tail))
                throw std::runtime_error("Invalid kidney rescue policy");
            s.kidney_rescue=static_cast<KidneyRescuePolicy>(rescue);
        }
        if (!(row >> std::ws).eof()) throw std::runtime_error("Extra data in future policy row");
        if (auto opening=schedule.early_opening.find(s.name);opening!=schedule.early_opening.end())
            s.early_opening=opening->second;
        if (auto batch=schedule.ranked_batches.find(s.name);batch!=schedule.ranked_batches.end()) {
            if (!schedule.save_nonuse || s.kidney_rescue!=KidneyRescuePolicy::native || schedule.out_of_sequence)
                throw std::runtime_error("Ranked batches require historical nonuse rates and an ordinary ranked match");
            s.ranked_batch=batch->second;
        }
        if (auto cold=schedule.cold_final_batches.find(s.name);cold!=schedule.cold_final_batches.end()) {
            if (s.ranked_batch || s.early_opening || s.kidney_rescue!=KidneyRescuePolicy::native || schedule.out_of_sequence)
                throw std::runtime_error("Cold final batches require ordinary allocation before the cold-time trigger");
            s.cold_final_batch=cold->second;
        }
        if (s.kidney_rescue!=KidneyRescuePolicy::native) {
            if (s.early_opening) throw std::runtime_error("Early opening requires ordinary kidney allocation");
            const bool uses_save_rates= !rescue_center_limit(s.kidney_rescue) &&
                s.kidney_rescue!=KidneyRescuePolicy::sequential;
            if ((uses_save_rates && !schedule.save_nonuse) || schedule.forecast.active() ||
                schedule.restored_count() || !schedule.occupied_teams.empty() || schedule.out_of_sequence ||
                s.unaccepted_kidney_update_seconds || s.released_kidney_match_probability>0)
                throw std::runtime_error("Paper rescue requires historical rates and a standalone market");
            if (rescue_tail_policy(s.kidney_rescue) &&
                (!schedule.save_cold_ischemia || schedule.clinical.active() || !schedule.program_proxy.empty() ||
                 !schedule.positive_donor_results.empty() || !schedule.documented_kidney_releases.empty() ||
                 !schedule.paired_biopsy_reports.empty()))
                throw std::runtime_error("Tail bound requires the published cold model and the fixed native response table");
        }
        if (s.use_prepared_donor_difficulty<0 || s.use_prepared_donor_difficulty>1 ||
            (s.use_prepared_donor_difficulty && !library.has_fitted_difficulty))
            throw std::runtime_error("A prepared difficulty comparison requires a fitted donor difficulty table");
        if (s.first_centers<1 || s.later_centers<1 || s.wave_max<1 || s.cadence<1 || s.review<1 ||
            s.teams<1 || s.provisional_target<1 || s.max_cold<1 || s.max_elapsed<1 ||
            s.primary_review<1 || s.patient_review<1 || s.crossmatch<1 ||
            s.patient_acceptance<0 || s.patient_acceptance>1 || s.primary_odds<=0 ||
            s.distance_weight<0 || s.program_range_scale<0 || s.release_scale<0 ||
            s.hard_odds<=0 || s.hard_odds>1 || s.withdraw_scale<0 || !std::isfinite(s.withdraw_scale) ||
            s.focal_action<0 || s.focal_action>2 ||
            s.max_concurrent_primary_offers<1 || s.max_concurrent_primary_offers>2 ||
            !std::isfinite(s.released_kidney_match_probability) || s.released_kidney_match_probability<0 ||
            s.released_kidney_match_probability>1)
            throw std::runtime_error("Invalid future policy options");
        if (s.withdraw_scale>0 && backups.rates.empty())
            throw std::runtime_error("Provisional withdrawal experiment requires a rate table");
        policies.push_back(std::move(s));
    }
    if (!scenarios.eof() || policies.empty()) throw std::runtime_error("No complete simulation run");
    for (const auto& [name,opening]:schedule.early_opening)
        if (!names.contains(name)) throw std::runtime_error("Unknown early opening scenario: "+name);
    for (const auto& [name,batch]:schedule.ranked_batches)
        if (!names.contains(name)) throw std::runtime_error("Unknown ranked batch scenario: "+name);
    for (const auto& [name,batch]:schedule.cold_final_batches)
        if (!names.contains(name)) throw std::runtime_error("Unknown cold final batch scenario: "+name);
    return policies;
}

int main(int argc,char** argv) {
    try {
        if (argc!=5 && argc!=6)
            throw std::runtime_error("usage: future_sim LIBRARY SCHEDULE SCENARIOS OUTPUT [BACKUP_RATES]");
        const Path schedule_folder=argv[2];
        const auto fitted_difficulty=std::filesystem::symlink_status(schedule_folder/"kidney_difficulty.tsv");
        Library library(argv[1],std::filesystem::exists(fitted_difficulty) ? schedule_folder : Path{});
        BackupWithdrawals backups(argc==6 ? Path(argv[5]) : Path{});
        auto schedule=Schedule(argv[2],library);
        schedule.use_generated_listing_programs(schedule_folder,library);
        const auto policies=read_scenarios(argv[3],library,backups,schedule);
        const bool online_credits=std::filesystem::exists(schedule_folder/"rescue_online_credits");
        if (online_credits &&
            (!schedule.rescue_calibration || !schedule.rescue_credits.empty() ||
             policies.size()!=2 || policies[0].kidney_rescue!=KidneyRescuePolicy::save_y1 ||
             policies[1].kidney_rescue!=KidneyRescuePolicy::kdpi_routed))
            throw std::runtime_error("Online rescue credits require calibrated SAVE Y=1 followed by KDPI routing");
        const bool trace_rank_reach=std::filesystem::exists(schedule_folder/"trace_rank_reach");
        int rank_reach_days=0;
        if (trace_rank_reach) {
            auto config=read(schedule_folder,"trace_rank_reach");
            if (!(config >> std::ws).eof() &&
                (!(config >> rank_reach_days) || rank_reach_days<1 || !(config >> std::ws).eof()))
                throw std::runtime_error("Rank reach trace expects a positive number of calendar days or an empty file");
        }
        Output output{Path(argv[4]),schedule.forecast.active(),!schedule.waiting_credit_updates.empty(),
                      !schedule.generated_dialysis_starts.empty(),!schedule.candidate_profile_updates.empty(),
                      schedule.post_acceptance_clock.active(),!schedule.liver_followup.empty(),
                      !schedule.generated_waiting_qualification.empty(),
                      std::filesystem::exists(Path(argv[2])/"trace_entrant_access"),!schedule.kidney_returns.empty(),
                      !schedule.waiting_time_transfers.empty(),!schedule.registration_activity.empty(),bool(schedule.medical_exit_rates),
                      std::filesystem::exists(schedule_folder/"trace_entrant_people"),
                      trace_rank_reach,rank_reach_days,std::filesystem::exists(schedule_folder/"trace_surgery_age")};
        if (schedule.generated_medical_urgency) {
            output.open(output.urgency_events,"generated_medical_urgency.csv");
            output.urgency_events << "scenario,listing,second,cause\n";
        }
        if (schedule.medical_activity_rates) {
            output.open(output.medical_activity,"waitlist_medical_activity.csv");
            output.medical_activity << "scenario,person,listing,second,event\n";
        }
        if (std::filesystem::exists(schedule_folder/"paired_kidney_biopsy_reports.tsv")) {
            output.open(output.paired_biopsies,"paired_kidney_biopsies.csv");
            output.paired_biopsies << "scenario,donor,second,used_for_difficulty,before_primary,prior_mask,updated_mask,left_difficulty_probability\n";
        }
        if (!schedule.first_kidney_left_by_program.empty() || schedule.kidney_side_biopsy) {
            output.open(output.kidney_side_decisions,"kidney_side_decisions.csv");
            output.kidney_side_decisions << "scenario,donor,second,rank,actor,program,scar_difference,left_probability,side\n";
        }
        if (schedule.generated_medical_urgency || std::filesystem::exists(schedule_folder/"trace_urgency_ranks")) {
            output.open(output.urgency_ranks,"medical_urgency_ranks.csv");
            output.urgency_ranks << "scenario,donor,second,listing,rank,allocation_class\n";
        }
        if (schedule.out_of_sequence) {
            output.open(output.out_of_sequence,"out_of_sequence.csv");
            output.open(output.out_of_sequence_consideration,"out_of_sequence_consideration.csv");
            output.out_of_sequence << "scenario,donor,second,rank,event,program,distance_nm,side,difficult,primary_without_initial_review,attempt\n";
            output.out_of_sequence_consideration << "scenario,donor,opened,kdpi_group,dcd,probability,scheduled\n";
        }
        if (schedule.range_refusal_reach) {
            output.open(output.range_refusal_reach,"range_refusal_reach.csv");
            output.range_refusal_reach << "scenario,donor,closed_notified,requested_unnotified,closed_unnotified,last_closed_rank\n";
        }
        if (!schedule.early_opening.empty()) {
            output.open(output.early_opening,"early_opening.csv");
            output.early_opening << "scenario,donor,second,cold_seconds,open_offer_units,programs,candidates\n";
        }
        if (!schedule.ranked_batches.empty() || !schedule.cold_final_batches.empty()) {
            output.open(output.ranked_batches,"ranked_batches.csv");
            output.ranked_batches << "scenario,donor,second,event,deadline,threshold_rank,candidate_limit,first_rank,"
                                  << "candidates,programs,consented,assigned\n";
        }
        if (!schedule.cold_final_batches.empty()) {
            output.open(output.cold_final_batches,"cold_final_batches.csv");
            output.cold_final_batches << "scenario,donor,trigger_second,second,cold_seconds,deadline,local_only,candidate_cap,"
                                      << "kidneys_open,programs,candidates,unnotified,awaiting_initial,nonlocal\n";
        }
        if (schedule.range_refusal_reach) {
            output.open(output.range_refusal_reach,"range_refusal_reach.csv");
            output.range_refusal_reach << "scenario,donor,closed_notified,requested_unnotified,closed_unnotified,last_closed_rank\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_primary_rank_outcomes")) {
            output.open(output.primary_rank_outcomes,"primary_rank_outcomes.csv");
            output.primary_rank_outcomes << "scenario,minimum_rank,maximum_rank,other_kidney,opened,patient_called,difficult_side";
            for (const auto* field:primary_outcome_names) output.primary_rank_outcomes << ',' << field;
            output.primary_rank_outcomes << ",pending\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_kidney_transport")) {
            output.open(output.kidney_transport,"kidney_transport.csv");
            output.kidney_transport << "scenario,donor,side,listing,surgery,departure,check_in,transport_distance_nm,origin\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_primary_program_starts")) {
            output.open(output.primary_program_starts,"primary_program_starts.csv");
            output.primary_program_starts << "scenario,donor,match,program,rank,offer_opened,review_started,deadline\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_primary_program_work")) {
            output.open(output.primary_program_work,"primary_program_work.csv");
            output.primary_program_work << "scenario,donor,match,program,rank,ranked_batch,restored,offer_opened,"
                << "queued,review_started,program_ended,deadline,outcome\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_provisional_progress")) {
            output.open(output.provisional_progress,"provisional_progress.csv");
            output.provisional_progress << "scenario,donor,observed_at,allocation_deadline,finished,placed,expired,transferred,minimum_rank,entered,"
                << "promoted,withdrawn,grouped_refused,closed_unavailable,closed_other,waiting_active,waiting_held,waiting_inactive\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_original_list_closure")) {
            output.open(output.original_list_closure,"original_list_closure.csv");
            output.original_list_closure << "scenario,donor,second,deadline,placed_sides,expired_sides,transferred_sides,"
                                            "state,entries,deepest_rank\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_ordinary_queue")) {
            output.open(output.ordinary_queue,"ordinary_queue.csv");
            output.ordinary_queue << "scenario,donor,second,reason";
            if (std::filesystem::exists(schedule_folder/"trace_initial_contacts")) output.ordinary_queue << ",rank";
            output.ordinary_queue << '\n';
        }
        if (std::filesystem::exists(schedule_folder/"trace_clamp_pending_notice")) {
            output.open(output.clamp_pending_notice,"clamp_pending_notice.csv");
            output.clamp_pending_notice << "scenario,donor,clamp,last_wave,pending,planned_notice,revised_notice\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_kidney_side_stages")) {
            output.open(output.kidney_side_stages,"kidney_side_stages.csv");
            output.kidney_side_stages << "scenario,donor,match,side,second,stage,mate_state,difficult,paired\n";
            if (!output.kidney_progress.is_open()) {
                output.open(output.kidney_progress,"forecast_kidney_progress.csv");
                output.kidney_progress << "scenario,donor,side,difficult,furthest,disposition\n";
            }
        }
        if (std::filesystem::exists(schedule_folder/"trace_original_rank_head.tsv")) {
            auto config=read(schedule_folder,"trace_original_rank_head.tsv");
            if (!(config>>output.original_rank_head_limit) || output.original_rank_head_limit<=0 ||
                !(config>>std::ws).eof())
                throw std::runtime_error("Original rank head trace requires one positive rank limit");
            output.open(output.original_rank_head,"original_rank_head.csv");
            output.original_rank_head.precision(std::numeric_limits<double>::max_digits10);
            output.original_rank_head << "scenario,donor,second,rank,person,listing,tier,ranking_kdpi,cpra,score_source,"
                                      "zero_abdr,distance_nm,dual,points,urgency_seconds,tiebreak_seconds\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_kidney_inventory.tsv")) {
            auto config=read(schedule_folder,"trace_kidney_inventory.tsv");
            while (!(config>>std::ws).eof()) {
                Time cutoff;
                if (!(config>>cutoff) || cutoff<0 || cutoff>schedule.horizon ||
                    (!output.kidney_inventory_times.empty() && cutoff<=output.kidney_inventory_times.back()))
                    throw std::runtime_error("Kidney inventory times must be increasing seconds within the simulation");
                output.kidney_inventory_times.push_back(cutoff);
            }
            if (output.kidney_inventory_times.empty()) throw std::runtime_error("Missing kidney inventory times");
            output.open(output.kidney_inventory,"kidney_inventory.csv");
            output.kidney_inventory << "scenario,second,cohort,awaiting_recovery,preclamp_holds,open,held_without_transport_clock,"
                                     "awaiting_departure,in_transit,awaiting_final_checks,awaiting_surgery,transplanted,expired\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_original_notice_order")) {
            output.open(output.notice_progress,"original_notice_progress.csv");
            output.open(output.placed_notice_order,"original_placed_notice_order.csv");
            output.notice_progress << "scenario,donor,first_acceptance,notices_before,notices_after,deepest_notice_before,"
                                      "deepest_notice_after,deepest_primary_after,deepest_patient_call_after\n";
            output.placed_notice_order << "scenario,donor,rank,accepted_at,first_notice_order\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_initial_responses")) {
            output.open(output.initial_responses,"initial_responses.csv");
            output.initial_responses << "scenario,donor,rank,event,second\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_initial_contacts")) {
            output.open(output.initial_contacts,"initial_contacts.csv");
            output.initial_contacts << "scenario,donor,contact,center,second,rank,contact_size,deadline,event\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_final_responses")) {
            output.open(output.final_responses,"final_responses.csv");
            output.final_responses << "scenario,donor,rank,event,second\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_rank_stage_time.tsv")) {
            auto config=read(schedule_folder,"trace_rank_stage_time.tsv");
            if (!(config>>output.rank_stage_threshold) || output.rank_stage_threshold<1 || !(config>>std::ws).eof())
                throw std::runtime_error("Rank stage time trace requires one positive rank threshold");
            output.open(output.rank_stage_times,"rank_stage_times.csv");
            output.rank_stage_times << "scenario,donor,threshold,rank,stage,second\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_first_acceptance_frontier")) {
            output.open(output.first_acceptance_frontier,"first_acceptance_frontier.csv");
            output.first_acceptance_frontier << "scenario,donor,match_opened,recovered,first_acceptance,first_acceptance_rank,"
                "deepest_notice,deepest_provisional,deepest_primary,deepest_patient_call,higher_provisional,higher_primary,"
                "higher_awaiting,higher_unnotified,higher_held_elsewhere\n";
        }
        if (schedule.recovery_damage) {
            output.open(output.recovery_damage,"recovery_damage.csv");
            output.recovery_damage << "scenario,donor,second,damaged_sides,withdrawn_sides,primary_closed,acceptances_cancelled\n";
        }
        if (schedule.recorded_kidney_weights) {
            output.open(output.kidney_weights,"kidney_donor_weights.csv");
            output.kidney_weights.precision(std::numeric_limits<double>::max_digits10);
            output.kidney_weights << "scenario,donor,weight_kg,recovered,en_bloc,ranked\n";
        }
        if (!schedule.candidate_cpra_updates.empty()) {
            output.open(output.cpra_updates,"candidate_cpra_updates.csv");
            output.cpra_updates.precision(std::numeric_limits<double>::max_digits10);
            output.cpra_updates << "scenario,profile,second,cpra,applied\n";
        }
        if (!schedule.heart_entries_after_kidney.empty() || !schedule.kidney_entries_after_heart.empty()) {
            output.open(output.linked_heart_entries,"linked_heart_entries.csv");
            output.linked_heart_entries << "scenario,second,entry,kidney_listing,admitted\n";
        }
        if (std::filesystem::exists(schedule_folder/"trace_heart_offers")) {
            output.open(output.heart_offers,"heart_offer_stages.csv");
            output.heart_offers << "scenario,donor,heart_ranked,size_excluded,heart_kidney_eligible_at_match,"
                                   "primary_offers,patient_offers,accepted\n";
        }
        std::uint64_t processed=0;
        int focal=schedule.focal;
        for (const auto& s:policies) {
            if (s.kidney_rescue!=KidneyRescuePolicy::native) {
                if (!output.rescue_donors.is_open()) {
                    output.open(output.rescue_donors,"rescue_donors.csv");
                    output.rescue_donors << "scenario,donor,save_rank,save_batch,routed,first_rescue_at,first_rescue_rank,waves,"
                       "rescue_contacts,max_rescue_centers,max_rescue_candidates,max_per_center,queued_contacts,"
                       "started_contacts,queue_seconds,timed_out_reviews,started_candidate_reviews,unavailable_at_reply,tail_bound";
                    if (schedule.rescue_calibration)
                        output.rescue_donors << ",contact_budget,outreach_deadline,last_wave_at";
                    output.rescue_donors << '\n';
                }
            }
            if (s.unaccepted_kidney_update_seconds && !output.candidate_updates.is_open()) {
                output.open(output.candidate_updates,"forecast_candidate_update_reruns.csv");
                output.candidate_updates << "scenario,donor,second,event,side_mask\n";
            }
            if (s.released_kidney_assistance_probability && !output.released_kidney_assistance.is_open()) {
                output.open(output.released_kidney_assistance,"released_kidney_assistance.csv");
                output.released_kidney_assistance << "scenario,donor,run,second,event,side_mask,rank\n";
            }
            if (!online_credits) processed+=Market(library,backups,schedule,s,output,focal).run();
        }
        if (online_credits) {
            int routed_focal=schedule.focal;
            Market reference(library,backups,schedule,policies[0],output,focal);
            Market routed(library,backups,schedule,policies[1],output,routed_focal);
            processed=reference.run_with_credit_consumer(routed);
        }
        if (!processed) throw std::runtime_error("No complete simulation run");
        output.finish();
        std::cout << processed << " events scheduled\n";
    } catch(const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
