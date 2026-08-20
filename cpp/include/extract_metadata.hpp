#pragma once

#include "common/types.hpp"
#include <string>
#include <vector>

namespace dedup {

// Extract read metadata (id and length) from FASTQ file
std::vector<ReadMetadata> extract_metadata(const std::string& fastq_path);

// Write log file with statistics
void write_metadata_log(
    const std::vector<ReadMetadata>& metadata,
    const std::string& log_path
);

}  // namespace dedup
