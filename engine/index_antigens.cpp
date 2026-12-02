// Compress the supplied donor/candidate intersection tables for one profile.
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Path = std::filesystem::path;

template<class Key>
auto ids(const Path& path) {
    std::ifstream in(path);
    std::unordered_map<Key, std::size_t> result;
    Key id{};
    while (in >> id) {
        if (!result.emplace(id, result.size()).second)
            throw std::runtime_error("Duplicate template ID in " + path.string());
    }
    if (!in.eof() || result.empty()) throw std::runtime_error("Bad index " + path.string());
    return result;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: index_antigens LIBRARY ANTIGEN_DATA");
        Path library(argv[1]), source(argv[2]);
        auto donors = ids<std::string>(library/"donor_keys.txt");
        auto candidates = ids<std::int64_t>(library/"candidate_keys.txt");
        std::vector<std::uint8_t> marks(donors.size()*candidates.size());
        const char* files[] = {"Any_Unacceptable_EQs", "Mismatches_Zero", "Mismatches_Zero_DR",
                               "Mismatches_Single_DR", "Mismatch_over_max_ABDR",
                               "Mismatch_over_max_A", "Mismatch_over_max_B",
                               "Mismatch_over_max_DR", "Mismatch_over_max_AB",
                               "Mismatch_over_max_ADR", "Mismatch_over_max_BDR"};
        for (int bit = 0; bit < static_cast<int>(std::size(files)); ++bit) {
            std::ifstream input(source/(std::string(files[bit])+".csv"));
            std::string line, previous;
            if (!std::getline(input, line) || !line.starts_with("don_id,cand_id"))
                throw std::runtime_error("Bad intersection header: " + std::string(files[bit]));
            auto d = donors.end();
            std::uint64_t kept = 0;
            std::uint8_t flag = 1 << (bit <= 4 ? bit : 4);
            while (std::getline(input, line)) {
                auto split = line.find(',');
                if (split == std::string::npos) throw std::runtime_error("Malformed antigen row");
                if (line.compare(0, split, previous) != 0) {
                    previous.assign(line, 0, split);
                    d = donors.find(previous);
                }
                if (d == donors.end()) continue;
                std::int64_t candidate{};
                auto last = line.data()+line.size();
                if (line.back() == '\r') --last;
                auto parsed = std::from_chars(line.data()+split+1, last, candidate);
                if (parsed.ec != std::errc{} || parsed.ptr != last)
                    throw std::runtime_error("Malformed candidate ID in antigen file");
                auto c = candidates.find(candidate);
                if (c != candidates.end()) {
                    marks[d->second*candidates.size()+c->second] |= flag;
                    ++kept;
                }
            }
            if (!input.eof()) throw std::runtime_error("Interruption reading antigen source");
            std::cout << files[bit] << '\t' << kept << std::endl;
        }
        std::ofstream out(library/"antigens.bin", std::ios::binary);
        out.write(reinterpret_cast<const char*>(marks.data()), marks.size());
        if (!out) throw std::runtime_error("Could not write antigen index");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
