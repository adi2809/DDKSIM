#pragma once

#include <array>
#include <cstdint>
#include <istream>
#include <stdexcept>
#include <string>
#include <vector>

struct KidneyRankTyping {
    using Groups = std::array<std::uint8_t, 6>;
    std::vector<Groups> donors, registrations;

    KidneyRankTyping(std::istream& input, std::size_t donor_count, int first_new_donor,
                     std::size_t registration_count)
        : donors(donor_count), registrations(registration_count) {
        bool has_donor=false, has_registration=false;
        while (input>>std::ws && !input.eof()) {
            std::string kind;
            int row;
            if (!(input>>kind>>row) || row<0)
                throw std::runtime_error("Invalid kidney rank typing row");
            const auto index=static_cast<std::size_t>(row);
            auto* records=kind=="donor" ? &donors : kind=="registration" ? &registrations : nullptr;
            if (!records || index>=records->size() || (*records)[index][0] ||
                (kind=="donor" && row<first_new_donor))
                throw std::runtime_error("Invalid or duplicate kidney rank typing row");
            auto& value=(*records)[index];
            for (std::size_t position=0;position<value.size();++position) {
                int group;
                if (!(input>>group) || group<0 || group>255 || (position%2==0 && group==0))
                    throw std::runtime_error("Invalid kidney rank typing group");
                value[position]=static_cast<std::uint8_t>(group);
            }
            has_donor|=kind=="donor";
            has_registration|=kind=="registration";
        }
        if (!has_donor || !has_registration)
            throw std::runtime_error("Kidney rank typing needs donor and registration groups");
    }

    std::uint8_t apply(int donor, int listing, std::uint8_t original) const {
        if (static_cast<std::size_t>(listing)>=registrations.size()) return original;
        const auto& source=donors[donor];
        const auto& target=registrations[listing];
        if (!source[0] || !target[0]) return original;
        const auto misses=[&](std::size_t index) {
            return source[index] && source[index]!=target[index/2*2] && source[index]!=target[index/2*2+1];
        };
        const int dr=misses(4)+misses(5);
        const bool zero_abdr=!dr && !misses(0) && !misses(1) && !misses(2) && !misses(3);
        constexpr std::uint8_t rank_bits=2|4|8;
        return (original&~rank_bits) | (zero_abdr ? 2 : 0) | (dr==0 ? 4 : dr==1 ? 8 : 0);
    }
};
