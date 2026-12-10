#include <array>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {

using Key = std::uint32_t;
using EntityKeys = std::unordered_map<std::string, std::vector<Key>>;

constexpr std::string_view pair_header =
    "pair_id\tprotein_A\tprotein_B\tentity_A\tentity_B\tentity_type_A\t"
    "entity_type_B\tlength_A\tlength_B\tpair_length\tshared_cc_ids\t"
    "shared_cc_names\tpair_class";

bool read_line(std::istream& input, std::string& line) {
    if (!std::getline(input, line)) {
        if (!input.eof() || input.bad()) {
            throw std::runtime_error("Input read failed");
        }
        return false;
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    return true;
}

Key parse_uint(std::string_view field) {
    if (field.empty()) {
        throw std::runtime_error("Expected an unsigned integer, got an empty field");
    }
    Key value = 0;
    const char* end = field.data() + field.size();
    const auto result = std::from_chars(field.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::runtime_error("Invalid unsigned integer: " + std::string(field));
    }
    return value;
}

EntityKeys load_keys(const char* path) {
    std::ifstream input(path);
    std::string line;
    if (!input || !read_line(input, line) || line != "entity_id\tkeys") {
        throw std::runtime_error("Missing or invalid keys TSV header: " + std::string(path));
    }
    EntityKeys entities;
    while (read_line(input, line)) {
        const auto tab = line.find('\t');
        if (tab == std::string::npos || tab == 0 ||
            line.find('\t', tab + 1) != std::string::npos) {
            throw std::runtime_error("Invalid keys TSV row: " + line);
        }
        auto [entity, inserted] = entities.try_emplace(line.substr(0, tab));
        if (!inserted) {
            throw std::runtime_error("Duplicate entity: " + entity->first);
        }
        auto& entries = entity->second;
        const std::string_view keys(line.data() + tab + 1, line.size() - tab - 1);
        for (std::size_t start = keys.find_first_not_of(' ');
             start != std::string_view::npos;) {
            const auto end = keys.find(' ', start);
            const auto key = parse_uint(keys.substr(start, end - start));
            if (!entries.empty() && key <= entries.back()) {
                throw std::runtime_error("Keys must be strictly increasing: " + entity->first);
            }
            entries.push_back(key);
            start = end == std::string_view::npos
                ? end : keys.find_first_not_of(' ', end);
        }
    }
    return entities;
}

std::array<std::string_view, 13> parse_pair(std::string_view line) {
    std::array<std::string_view, 13> fields;
    std::size_t start = 0;
    for (std::size_t column = 0; column < fields.size(); ++column) {
        const auto tab = line.find('\t', start);
        if ((tab == std::string_view::npos) != (column == fields.size() - 1)) {
            throw std::runtime_error("Expected 13 fields in pair row: " + std::string(line));
        }
        fields[column] = line.substr(start, tab - start);
        if (tab != std::string_view::npos) {
            start = tab + 1;
        }
    }
    return fields;
}

struct Counts {
    std::uint64_t uni = 0;
    std::uint64_t env = 0;

    std::uint64_t total() const { return uni + env; }
};

Counts encode_intersection(const std::vector<Key>& left,
                           const std::vector<Key>& right,
                           std::vector<unsigned char>& bytes) {
    Counts counts;
    bytes.clear();
    auto a = left.begin();
    auto b = right.begin();
    while (a != left.end() && b != right.end()) {
        if (*a < *b) {
            ++a;
        } else if (*b < *a) {
            ++b;
        } else {
            const auto key = *a;
            // Write explicitly in little-endian order on every host.
            for (unsigned shift = 0; shift < 32; shift += 8) {
                bytes.push_back(static_cast<unsigned char>(key >> shift));
            }
            if (key & 1U) {
                ++counts.env;
            } else {
                ++counts.uni;
            }
            ++a;
            ++b;
        }
    }
    return counts;
}

void build_shard(char** paths) {
    const auto entities = load_keys(paths[0]);
    std::ifstream input(paths[1]);
    std::string line;
    if (!input || !read_line(input, line) || line != pair_header) {
        throw std::runtime_error("Missing or invalid pair TSV header: " + std::string(paths[1]));
    }
    std::ofstream index(paths[2]);
    std::ofstream taxa(paths[3], std::ios::binary);
    std::ofstream summary(paths[4]);
    if (!index || !taxa || !summary) {
        throw std::runtime_error("Cannot create shard output files");
    }
    index << pair_header
          << "\ttaxa_offset\tuniref30_paired_rows\tenvironmental_paired_rows"
             "\ttotal_paired_rows\tstatus\n";

    Counts totals;
    std::uint64_t pairs = 0;
    std::uint64_t both_sources_pairs = 0;
    std::uint64_t query_only_pairs = 0;
    std::vector<unsigned char> bytes;
    while (read_line(input, line)) {
        const auto fields = parse_pair(line);
        const auto left = entities.find(std::string(fields[3]));
        const auto right = entities.find(std::string(fields[4]));
        if (left == entities.end() || right == entities.end()) {
            throw std::runtime_error("Missing keys for one or both entities in " +
                                     std::string(fields[0]));
        }
        const std::uint64_t length_a = parse_uint(fields[7]);
        const std::uint64_t length_b = parse_uint(fields[8]);
        const auto pair_length = parse_uint(fields[9]);
        if (length_a == 0 || length_b == 0 || length_a + length_b != pair_length ||
            pair_length > 2700) {
            throw std::runtime_error("Invalid chain or total length for " + std::string(fields[0]));
        }
        const auto matched = encode_intersection(left->second, right->second, bytes);
        if (!bytes.empty()) {
            taxa.write(reinterpret_cast<const char*>(bytes.data()),
                       static_cast<std::streamsize>(bytes.size()));
        }
        index << line << '\t' << totals.total() << '\t' << matched.uni << '\t'
              << matched.env << '\t' << matched.total() << '\t'
              << (matched.total() ? "paired" : "query_only") << '\n';
        if (!index || !taxa) {
            throw std::runtime_error("Shard output write failed");
        }
        ++pairs;
        both_sources_pairs += matched.uni > 0 && matched.env > 0;
        query_only_pairs += matched.total() == 0;
        totals.uni += matched.uni;
        totals.env += matched.env;
    }
    summary << "{\n"
            << "  \"pairs\": " << pairs << ",\n"
            << "  \"uni_rows\": " << totals.uni << ",\n"
            << "  \"env_rows\": " << totals.env << ",\n"
            << "  \"both_sources_pairs\": " << both_sources_pairs << ",\n"
            << "  \"query_only_pairs\": " << query_only_pairs << ",\n"
            << "  \"taxa_keys\": " << totals.total() << "\n}\n";
    index.close();
    taxa.close();
    summary.close();
    if (!index || !taxa || !summary) {
        throw std::runtime_error("Shard output close failed");
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "Usage: pair_shard KEYS_TSV INPUT_PAIRS_TSV OUT_INDEX_TSV "
                     "OUT_TAXA_BIN OUT_SUMMARY_JSON\n";
        return 2;
    }
    try {
        build_shard(argv + 1);
    } catch (const std::exception& error) {
        std::cerr << "pair_shard: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
