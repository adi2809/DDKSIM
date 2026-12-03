#pragma once

#include "future_market.h"
#include <map>
#include <memory>
#include <set>
#include <sstream>

enum class LaterChoice { accept_any, accept_qualifying, decline_all, modeled };
constexpr double no_kdpi_improvement = -101;

struct FocalRule {
    bool accept_index{};
    int later_choice{};
    double maximum_kdpi{}, minimum_improvement{}, maximum_age_years{};
    int required_dcd{}, maximum_distance{};
    int accept_after_days{};
    double maximum_kdpi_dcd{100}, maximum_kdpi_non_dcd{100};
    int stricter_kdpi_day{};
    double stricter_maximum_kdpi{100};
    int inactive_start_day{}, inactive_end_day{};
    bool medical_inactivity{};

    bool accepts(Time elapsed, const Donor* current, const Donor& later, double distance, bool modeled_response) const {
        if (elapsed < static_cast<Time>(accept_after_days)*day) return false;
        switch (static_cast<LaterChoice>(later_choice)) {
            case LaterChoice::accept_any: return true;
            case LaterChoice::decline_all: return false;
            case LaterChoice::modeled: return modeled_response;
            case LaterChoice::accept_qualifying:
                return later.kdpi <= maximum_kdpi &&
                       (elapsed < static_cast<Time>(stricter_kdpi_day)*day || later.kdpi <= stricter_maximum_kdpi) &&
                       later.kdpi <= (later.dcd ? maximum_kdpi_dcd : maximum_kdpi_non_dcd) &&
                       (minimum_improvement==no_kdpi_improvement || (current && current->kdpi-later.kdpi >= minimum_improvement)) &&
                       (required_dcd < 0 || later.dcd == required_dcd) &&
                       (maximum_age_years < 0 || (later.age_months >= 0 && later.age_months/12 <= maximum_age_years)) &&
                       (maximum_distance < 0 || distance <= maximum_distance);
        }
        throw std::logic_error("Invalid focal choice");
    }
};

enum class IndexStatus { unnotified, provisional, closed, awaiting_review, held };

struct IndexRank {
    int listing{};
    double distance{};
    int status{};
    bool dual{};
    int allocation_class{};
};

struct IndexContact {
    Time deadline;
    Time elapsed_review;
    Time team_remaining;
    std::vector<int> positions;
    int queue_order{-1};
    Time notice_age{-1};
};

struct IndexHoldTransport {
    Time accepted, departure, check_in, reperfusion;
    int final_check_passes;
};

struct IndexHold {
    int listing{-1};
    Time final_check{};
    int position{-1}, sides{};
    std::optional<IndexHoldTransport> transport;
};

struct IndexKidneyLocation { int profile{-1}; Time available{}; };

inline int offer_side_mask(int side) { return side==2 ? 3 : 1<<side; }

enum class PrimaryPhase { none, program_review, patient_reply, queued_program_review };

struct IndexPrimary {
    int listing, side;
    Time deadline;
    int phase;
    Time elapsed;
};

struct RestoredAllocation {
    int focal_listing{-1}, side{-1}, open_sides{}, placed_sides{}, expired_sides{}, primary_tried{};
    Time decision_deadline{}, allocation_end{};
    Time ready{}, next_notification{-1}, primary_elapsed{};
    int phase{};
    int primary_position{-1}, other_primary_position{-1};
    bool en_bloc=false;
    std::optional<IndexPrimary> other_primary;
    std::optional<Time> match_started;
    std::unique_ptr<RestoredAllocation> other_match;
    std::vector<IndexRank> ranks;
    std::vector<IndexContact> contacts;
    std::array<IndexHold,2> holds;
    std::array<IndexKidneyLocation,2> open_kidney_locations;
    int release_hospital_profile=-1;

    RestoredAllocation(const Path& folder,bool current,bool independent_side=false) {
        if (current && !std::filesystem::exists(folder/"index_offer.tsv")) return;
        auto offer = read(folder,current ? "index_offer.tsv" : "allocation.tsv");
        if (!(offer >> focal_listing >> side >> open_sides >> placed_sides >> decision_deadline >> allocation_end))
            throw std::runtime_error("Malformed starting allocation");
        if (current) {
            offer >> std::ws;
            if (!offer.eof() && !(offer >> expired_sides >> primary_tried >> next_notification))
                throw std::runtime_error("Malformed current offer history");
        } else if (!(offer >> expired_sides >> primary_tried >> ready >> next_notification >> phase >> primary_elapsed)) {
            throw std::runtime_error("Malformed pre-existing allocation state");
        }
        require_end(offer,"starting allocation");
        if (std::filesystem::exists(folder/"en_bloc.tsv")) {
            auto mode=read(folder,"en_bloc.tsv");
            int value;
            if (!(mode>>value) || value!=1 || independent_side)
                throw std::runtime_error("Invalid starting en bloc match");
            require_end(mode,"starting en bloc match");
            en_bloc=true;
        }
        bool has_primary=focal_listing>=0;
        if (open_sides<0 || open_sides>3 || placed_sides<0 || placed_sides>3 || expired_sides<0 || expired_sides>3 ||
            (open_sides&placed_sides) || ((open_sides|placed_sides)&expired_sides) || allocation_end<=0 ||
            ready<0 || next_notification < -1 || (next_notification>=0 && next_notification>=allocation_end) ||
            primary_tried<0 || primary_tried>3 || phase<0 ||
            phase>static_cast<int>(PrimaryPhase::queued_program_review) || primary_elapsed<0 ||
            (has_primary && (side<0 || side>2 || (open_sides&offer_side_mask(side))!=offer_side_mask(side) || ready!=0 ||
                             decision_deadline<0 || decision_deadline>allocation_end)) ||
            (phase==static_cast<int>(PrimaryPhase::queued_program_review) &&
                (decision_deadline>hour || primary_elapsed>hour-decision_deadline)) ||
            (!has_primary && (current || focal_listing!=-1 || side!=-1 || decision_deadline!=-1 || phase!=0 || primary_elapsed!=0)) ||
            (!current && has_primary && (phase==0 || (primary_tried&offer_side_mask(side))!=offer_side_mask(side))))
            throw std::runtime_error("Invalid starting allocation state");
        if (current) primary_tried|=offer_side_mask(side);
        if (en_bloc && (side==0 || side==1 || placed_sides || expired_sides ||
                        (open_sides!=0 && open_sides!=3) || (primary_tried!=0 && primary_tried!=3)))
            throw std::runtime_error("An en bloc match must contain both kidneys together");
        if (std::filesystem::exists(folder/"match_start.tsv")) {
            auto clock=read(folder,"match_start.tsv");
            Time start;
            if (!(clock>>start) || start>0) throw std::runtime_error("Invalid starting match clock");
            require_end(clock,"starting match clock");
            match_started=start;
        }

        if (std::filesystem::exists(folder/"other_primary.tsv")) {
            auto pending=read(folder,"other_primary.tsv");
            IndexPrimary other{};
            if (!(pending >> other.listing >> other.side >> other.deadline >> other.phase >> other.elapsed) ||
                !has_primary || side==2 || other.listing<0 || other.listing==focal_listing ||
                other.side<0 || other.side>1 || other.side==side || !(open_sides&(1<<other.side)) ||
                !(primary_tried&(1<<other.side)) || other.deadline<0 ||
                other.deadline>std::min<Time>(hour,allocation_end) || other.phase<1 ||
                other.phase>static_cast<int>(PrimaryPhase::queued_program_review) ||
                other.elapsed<0 || other.elapsed>hour-other.deadline)
                throw std::runtime_error("Invalid second primary in starting allocation");
            require_end(pending,"second starting primary");
            other_primary=other;
        }

        auto listing_rows = read(folder,"index_ranks.tsv");
        std::map<std::pair<int,bool>,int> rank_by_entry;
        std::set<int> awaiting_review;
        std::set<int> held_listings;
        for (std::string line; std::getline(listing_rows,line);) {
            std::istringstream record(line);
            if ((record>>std::ws).eof()) continue;
            IndexRank row;
            int dual=0, position=static_cast<int>(ranks.size());
            if (!(record >> row.listing >> row.distance >> row.status) || row.listing < 0 ||
                !std::isfinite(row.distance) || row.distance < 0 || row.distance > 11000 ||
                row.status < 0 || row.status > 4 ||
                (!(record>>std::ws).eof() && (!(record>>dual) || (dual!=0 && dual!=1) ||
                                             (dual && (en_bloc || independent_side)))))
                throw std::runtime_error("Malformed or repeated index ranking row");
            if (!(record>>std::ws).eof() &&
                (!(record>>row.allocation_class) || row.allocation_class<0 || row.allocation_class>43))
                throw std::runtime_error("Invalid starting kidney allocation classification");
            require_end(record,"starting ranking row");
            row.dual=dual!=0;
            if (!rank_by_entry.emplace(std::make_pair(row.listing,row.dual),position).second)
                throw std::runtime_error("Repeated starting ranking entry");
            auto status = static_cast<IndexStatus>(row.status);
            if (row.listing==focal_listing && row.dual==(side==2 && !en_bloc)) {
                if (status != IndexStatus::provisional)
                    throw std::runtime_error("The focal listing must have the current primary offer");
                primary_position=position;
            } else if (other_primary && row.listing==other_primary->listing && !row.dual) {
                if (status!=IndexStatus::provisional)
                    throw std::runtime_error("The second primary listing must have a primary offer");
                other_primary_position=position;
            } else if (has_primary && !other_primary && primary_position<0 &&
                       status != IndexStatus::closed && status != IndexStatus::held) {
                throw std::runtime_error("A higher-ranked index entry is still open");
            }
            if (status == IndexStatus::awaiting_review) awaiting_review.insert(position);
            if (status == IndexStatus::held) held_listings.insert(position);
            ranks.push_back(row);
        }
        if (!listing_rows.eof() || (has_primary && primary_position<0) || (other_primary && other_primary_position<0))
            throw std::runtime_error("Incomplete starting ranking");

        const bool rank_contacts=std::filesystem::exists(folder/"index_rank_contacts.tsv");
        if (rank_contacts && std::filesystem::exists(folder/"index_contacts.tsv"))
            throw std::runtime_error("Choose one starting notice format");
        if (rank_contacts || std::filesystem::exists(folder/"index_contacts.tsv")) {
            auto contact_rows = read(folder,rank_contacts ? "index_rank_contacts.tsv" : "index_contacts.tsv");
            Time deadline;
            while (contact_rows >> deadline) {
                std::size_t count;
                Time elapsed, team_remaining;
                if (!(contact_rows >> elapsed >> team_remaining >> count) || deadline<0 || deadline>allocation_end ||
                    deadline>hour || count==0 || count>awaiting_review.size() || elapsed < -1 || team_remaining < 0 ||
                    (elapsed < 0 && team_remaining != 0) || deadline+elapsed>hour)
                    throw std::runtime_error("Invalid outstanding index notice");
                IndexContact contact{deadline,elapsed,team_remaining,{}};
                while (count--) {
                    int reference;
                    if (!(contact_rows >> reference))
                        throw std::runtime_error("An outstanding notice does not match the index ranking");
                    if (!rank_contacts) {
                        auto entry=rank_by_entry.find({reference,false});
                        reference=entry==rank_by_entry.end() ? -1 : entry->second;
                    }
                    if (awaiting_review.erase(reference)!=1)
                        throw std::runtime_error("An outstanding notice does not match the index ranking");
                    contact.positions.push_back(reference);
                }
                contacts.push_back(std::move(contact));
            }
            if (!contact_rows.eof()) throw std::runtime_error("Malformed outstanding index notices");
        }
        if (!awaiting_review.empty()) throw std::runtime_error("The index ranking is missing outstanding notices");
        if (std::filesystem::exists(folder/"index_notice_age.tsv")) {
            auto ages=read(folder,"index_notice_age.tsv");
            int position;
            Time age;
            while (ages>>position) {
                if (!(ages>>age) || position<0 || static_cast<std::size_t>(position)>=contacts.size() || age<0 || age>hour)
                    throw std::runtime_error("Invalid starting notice age");
                auto& notice=contacts[position];
                if (notice.notice_age>=0 || age<notice.elapsed_review || std::min(hour-age,allocation_end)!=notice.deadline)
                    throw std::runtime_error("Starting notice age disagrees with its review or deadline");
                notice.notice_age=age;
            }
            if (!ages.eof()) throw std::runtime_error("Malformed starting notice age table");
        }
        if (std::filesystem::exists(folder/"index_queue.tsv")) {
            auto order_rows=read(folder,"index_queue.tsv");
            int position, order;
            while (order_rows >> position) {
                if (!(order_rows >> order) || position<0 || static_cast<std::size_t>(position)>=contacts.size() ||
                    order<0 || contacts[position].elapsed_review>=0 || contacts[position].queue_order>=0)
                    throw std::runtime_error("Invalid inherited program queue order");
                contacts[position].queue_order=order;
            }
            if (!order_rows.eof()) throw std::runtime_error("Malformed inherited program queue order");
        }

        if (std::filesystem::exists(folder/"index_held.tsv")) {
            auto held_rows = read(folder,"index_held.tsv");
            int held_side;
            IndexHold hold;
            int occupied=open_sides|placed_sides|expired_sides;
            while (held_rows >> held_side) {
                if (!(held_rows >> hold.listing >> hold.final_check) || held_side<0 || held_side>2 ||
                    (en_bloc && held_side!=2))
                    throw std::runtime_error("Invalid held kidney in the index state");
                auto entry=rank_by_entry.find({hold.listing,held_side==2 && !en_bloc});
                hold.sides=offer_side_mask(held_side);
                if ((occupied&hold.sides) || entry==rank_by_entry.end() || held_listings.erase(entry->second)!=1)
                    throw std::runtime_error("Invalid held kidney in the index state");
                occupied|=hold.sides;
                hold.position=entry->second;
                holds[held_side==2 ? 0 : held_side]=hold;
            }
            if (!held_rows.eof()) throw std::runtime_error("Malformed held kidney information");
        }
        if (!held_listings.empty()) throw std::runtime_error("The index ranking is missing a held kidney");
        if (std::filesystem::exists(folder/"index_held_transport.tsv")) {
            auto trips=read(folder,"index_held_transport.tsv");
            int held_side;
            while (trips>>held_side) {
                IndexHoldTransport trip{};
                if (!(trips>>trip.accepted>>trip.departure>>trip.check_in>>trip.reperfusion>>trip.final_check_passes) ||
                    held_side<0 || held_side>2 || trip.accepted>0 || trip.departure>0 || trip.check_in<trip.departure ||
                    trip.final_check_passes< -1 || trip.final_check_passes>1)
                    throw std::runtime_error("Invalid transport for a starting held kidney");
                auto& hold=holds[held_side==2 ? 0 : held_side];
                if (hold.sides!=offer_side_mask(held_side) || hold.transport ||
                    trip.check_in>hold.final_check || trip.reperfusion<hold.final_check || trip.reperfusion<0)
                    throw std::runtime_error("Held kidney transport needs the matching side and ordered check-in and checks");
                hold.transport=trip;
            }
            if (!trips.eof()) throw std::runtime_error("Malformed held kidney transport");
        }
        for (const auto& hold:holds) {
            if (hold.listing>=0 && hold.final_check<0 &&
                (!hold.transport || hold.transport->final_check_passes!=1))
                throw std::runtime_error("A past held-kidney check needs documented passage and pending reperfusion");
        }
        if (std::filesystem::exists(folder/"index_open_kidney_locations.tsv")) {
            auto locations=read(folder,"index_open_kidney_locations.tsv");
            int located=0, open_side;
            while (locations>>open_side) {
                IndexKidneyLocation at{};
                if (!(locations>>at.profile>>at.available) || open_side<0 || open_side>2 ||
                    (en_bloc && open_side!=2) || at.profile<0)
                    throw std::runtime_error("Invalid starting open kidney location");
                const int mask=offer_side_mask(open_side);
                if ((located&mask) || (open_sides&mask)!=mask)
                    throw std::runtime_error("Kidney location needs distinct open sides on the starting match");
                located|=mask;
                for (int s=0;s<2;++s) if (mask&(1<<s)) open_kidney_locations[s]=at;
            }
            if (!locations.eof()) throw std::runtime_error("Malformed open kidney locations");
        }
        if (std::filesystem::exists(folder/"index_release_hospital.tsv")) {
            auto hospital=read(folder,"index_release_hospital.tsv");
            if (!(hospital>>release_hospital_profile) || release_hospital_profile<0)
                throw std::runtime_error("Invalid starting released match hospital");
            require_end(hospital,"starting released match hospital");
        }
        if (open_sides==0 && holds[0].listing<0 && holds[1].listing<0)
            throw std::runtime_error("The snapshot includes an allocation that has already closed");
        if ((primary_tried & ~local_sides())!=0)
            throw std::runtime_error("Primary history includes a kidney side outside this starting match");
        if (match_started) {
            if (*match_started > -primary_elapsed || (other_primary && *match_started > -other_primary->elapsed))
                throw std::runtime_error("A starting primary review predates its match");
            for (const auto& notice:contacts) {
                Time age=notice.notice_age;
                if (age<0) age=std::max(notice.elapsed_review,hour-notice.deadline);
                if (*match_started > -age) throw std::runtime_error("A starting notice predates its match");
            }
        }
        if (independent_side && (!match_started || placed_sides || expired_sides || other_primary ||
            (local_sides()!=1 && local_sides()!=2)))
            throw std::runtime_error("A separate starting match must contain one open or held side and its own match clock");
        if (std::filesystem::exists(folder/"other_match")) {
            if (independent_side || en_bloc) throw std::runtime_error("A separate match requires another available side");
            other_match=std::make_unique<RestoredAllocation>(folder/"other_match",false,true);
            if ((local_sides() & other_match->local_sides()) || other_match->allocation_end>allocation_end)
                throw std::runtime_error("Separate starting matches need distinct kidney sides and a shared allocation limit");
        }
    }

    int local_sides() const {
        int mask=open_sides|placed_sides|expired_sides;
        for (const auto& hold:holds) mask|=hold.sides;
        return mask;
    }
    int primary_slot() const { return side==2 ? 0 : side; }
    int recovered_mask() const {
        return local_sides() | (other_match ? other_match->local_sides() : 0);
    }

private:
    static void require_end(std::istream& stream,const char* record) {
        std::string extra;
        if (stream >> extra || !stream.eof()) throw std::runtime_error(std::string("Extra data in ")+record);
    }
};

struct ForecastStart : RestoredAllocation {
    std::map<std::string,FocalRule> rules;

    explicit ForecastStart(const Path& folder) : RestoredAllocation(folder,true) {
        if (!has_offer() && !std::filesystem::exists(folder/"focal_rules.tsv")) return;

        auto policy_rows = read(folder,"focal_rules.tsv");
        for (std::string line; std::getline(policy_rows,line);) {
            std::istringstream row(line);
            std::string name;
            if (!(row >> name)) continue;
            FocalRule rule;
            if (!(row >> rule.accept_index >> rule.later_choice >> rule.maximum_kdpi >>
                  rule.minimum_improvement >> rule.required_dcd >> rule.maximum_age_years >> rule.maximum_distance >>
                  rule.accept_after_days))
                throw std::runtime_error("Malformed focal scenario rule");
            if (!(row >> std::ws).eof() && !(row >> rule.maximum_kdpi_dcd >> rule.maximum_kdpi_non_dcd))
                throw std::runtime_error("Malformed focal KDPI limits");
            if (!(row >> std::ws).eof() &&
                (!(row >> rule.stricter_kdpi_day >> rule.stricter_maximum_kdpi) ||
                 (rule.stricter_kdpi_day == 0 ? rule.stricter_maximum_kdpi != 100 :
                  rule.stricter_kdpi_day < 1 || rule.stricter_kdpi_day > max_market_days ||
                  rule.later_choice != static_cast<int>(LaterChoice::accept_qualifying) ||
                  !(rule.stricter_maximum_kdpi >= 0 && rule.stricter_maximum_kdpi <= rule.maximum_kdpi))))
                throw std::runtime_error("Malformed scheduled focal KDPI limit");
            if (!(row >> std::ws).eof() &&
                (!(row >> rule.inactive_start_day >> rule.inactive_end_day) || rule.inactive_start_day < 1 ||
                 rule.inactive_end_day <= rule.inactive_start_day || rule.inactive_end_day > max_market_days))
                throw std::runtime_error("Malformed focal inactivity interval");
            if (!(row >> std::ws).eof() && (!(row >> rule.medical_inactivity) || !rule.inactive_start_day))
                throw std::runtime_error("Malformed focal medical inactivity indicator");
            if (!(row >> std::ws).eof() ||
                rule.later_choice < 0 || rule.later_choice > static_cast<int>(LaterChoice::modeled) ||
                rule.maximum_kdpi < 0 || rule.maximum_kdpi > 100 ||
                !(rule.maximum_kdpi_dcd >= 0 && rule.maximum_kdpi_dcd <= 100) ||
                !(rule.maximum_kdpi_non_dcd >= 0 && rule.maximum_kdpi_non_dcd <= 100) ||
                (rule.minimum_improvement!=no_kdpi_improvement && (rule.minimum_improvement < -100 || rule.minimum_improvement > 100)) ||
                (!has_offer() && (rule.accept_index || rule.minimum_improvement!=no_kdpi_improvement)) ||
                rule.accept_after_days<0 || rule.accept_after_days>max_market_days ||
                (rule.accept_after_days>0 && rule.later_choice==static_cast<int>(LaterChoice::decline_all)) ||
                rule.required_dcd < -1 || rule.required_dcd > 1 || rule.maximum_age_years < -1 ||
                rule.maximum_distance < -1 || !rules.emplace(name,rule).second)
                throw std::runtime_error("Malformed or repeated focal scenario rule");
        }
        if (!policy_rows.eof() || rules.empty()) throw std::runtime_error("Missing focal scenario rules");
    }

    bool has_offer() const { return focal_listing>=0; }
    bool active() const { return !rules.empty(); }
};
