#pragma once

#include "common/types.hpp"
#include "common/json_utils.hpp"
#include <string>
#include <vector>
#include <unordered_map>

namespace dedup {

// A single aligned sequence with its quality data
struct AlignedRead {
    std::string id;
    std::string aligned_seq;   // includes gap characters '-'
    std::string quality;       // original quality (ungapped)
};

// Build consensus directly from spoa's consensus output.
// Assigns flat quality based on mean Phred across all reads in the cluster.
// Returns a Read with:
//   - id: "{rep_id}_cons{cluster_size}"
//   - sequence: spoa's POA consensus
//   - quality: flat quality string (mean cluster Phred, capped at Q40)
Read build_direct_consensus(
    const std::string& consensus_seq,
    const std::string& rep_id,
    size_t cluster_size,
    const JsonValue& cluster_quals
);

// Full pipeline: read spoa consensus, assign quality, write output FASTQ
void build_consensus_fastq(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& alns_dir,
    const std::string& quals_json_path,
    const std::string& singletons_path,
    const std::string& out_reads_path,
    const std::string& out_dupes_path
);

}  // namespace dedup
