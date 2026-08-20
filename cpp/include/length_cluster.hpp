#pragma once

#include "common/types.hpp"
#include <string>
#include <vector>
#include <unordered_map>

namespace dedup {

// Length clustering statistics
struct LengthClusterStats {
    size_t total_reads = 0;
    size_t total_bins = 0;
    size_t singleton_bins = 0;
    size_t discarded_reads = 0;
    size_t fastq_files_written = 0;
};

// Cluster reads by length using tolerance-based grouping
// Returns: {bin_id -> [ReadMetadata, ...]}
std::unordered_map<std::string, std::vector<ReadMetadata>>
cluster_by_length(
    const std::vector<ReadMetadata>& reads,
    double tolerance,
    size_t min_size,
    LengthClusterStats& stats
);

// Write FASTQ files for each non-singleton bin
void write_bin_fastqs(
    const std::unordered_map<std::string, std::vector<ReadMetadata>>& bins,
    const std::unordered_map<std::string, Read>& reads_map,
    const std::string& output_dir,
    LengthClusterStats& stats
);

// Write length clustering log
void write_length_cluster_log(
    const LengthClusterStats& stats,
    const std::string& log_path
);

}  // namespace dedup
