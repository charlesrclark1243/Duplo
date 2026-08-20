#pragma once

#include "common/types.hpp"
#include <string>

namespace dedup {

// Extract per-cluster FASTA files and quality data for consensus generation.
// Multi-member clusters get a .fasta file (for MAFFT) and quality data saved to JSON.
// Singletons and size-1 clusters are written directly to singletons FASTQ.
void extract_consensus_inputs(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& fastas_dir,
    const std::string& quals_json_path,
    const std::string& singletons_path
);

}  // namespace dedup
