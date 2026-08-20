#pragma once

#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace dedup {

// Represents a FASTQ read
struct Read {
    std::string id;
    std::string sequence;
    std::string quality;

    size_t length() const { return sequence.size(); }
};

// Read metadata for clustering
struct ReadMetadata {
    std::string read_id;
    size_t read_length;
};

}  // namespace dedup
