#pragma once

#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>

namespace dedup {

// Per-parent convergence result
struct ParentResult {
    std::string parent_id;
    // Updated expansion map: rep_id -> [original_read_ids]
    std::unordered_map<std::string, std::vector<std::string>> new_exp;
    int curr_count;
    bool converged;
    // Sub-bin IDs if converged (for assemble_final_clusters)
    std::vector<std::string> done_sub_bins;
    // Next-iteration sub-bin IDs if still active
    std::vector<std::string> next_sub_bins;
};

struct CheckConvergenceConfig {
    std::string manifest_path;
    std::string status_out;
    std::string next_split_out;
    std::string current_split;
    std::string outdir;
    std::string sample;
    int iteration;
    int max_iterations;
    int max_bin_size;
    double convergence_tolerance;
    int overlap;
};

// Run the convergence check (replaces check_merge_convergence.py)
void check_convergence(const CheckConvergenceConfig& config);

}  // namespace dedup
