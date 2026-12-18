#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include "common/merge_utils.hpp"
#include <iostream>
#include <filesystem>
#include <algorithm>
#include <random>
#include <stdexcept>
#include <getopt.h>

namespace fs = std::filesystem;

namespace dedup {

void collect_merge_input(
    const std::string& split_json_path,
    const std::string& reps_dir,
    const std::string& clusters_dir,
    const std::string& out_manifest_path,
    const std::string& out_dir,
    const std::string& out_split_json_path,
    size_t max_bin_size,
    size_t overlap,
    size_t k_reps
) {
    // Load split tracking JSON
    auto split_json = load_json(split_json_path);
    const auto& bins_obj = split_json["bins"].as_object();
    const auto& split_parents_obj = split_json["split_parents"].as_object();

    fs::create_directories(out_dir);

    // Build manifest
    JsonValue manifest = JsonValue::make_object();

    // Track which parents need merging
    JsonValue parents_to_merge = JsonValue::make_array();

    // Collect unsplit cluster data (pass-through)
    JsonValue unsplit_clusters = JsonValue::make_object();

    // Build expansion maps: for each split parent, map rep_id -> [original_read_ids]
    JsonValue expansion_maps = JsonValue::make_object();

    // Cache initial rep counts per parent (avoids re-reading FASTQs in convergence check)
    JsonValue initial_rep_counts = JsonValue::make_object();

    // Track merge sub-bins per parent (for split JSON)
    JsonValue merge_sub_bins = JsonValue::make_object();

    // Process unsplit bins: load their ordered clusters directly
    for (const auto& [bin_id, info] : bins_obj) {
        const auto& parent = info["parent"];
        if (parent.type() == JsonValue::Null) {
            // Unsplit bin — load its ordered clusters
            std::string clusters_path = clusters_dir + "/" + bin_id + "_ordered_clusters.json";
            if (!fs::exists(clusters_path)) {   // every bin is clustered, so this means a failed step
                throw std::runtime_error("missing clusters file " + clusters_path);
            }
            auto clusters = load_json(clusters_path);
            unsplit_clusters[bin_id] = std::move(clusters);
        }
    }

    // Process split parents: concat sub-bin reps, build expansion maps, shuffle+split
    for (const auto& [parent_id, children_json] : split_parents_obj) {
        parents_to_merge.array().push_back(JsonValue(parent_id));

        // Build expansion map for this parent
        JsonValue parent_expansion = JsonValue::make_object();

        // Collect all reps into memory for shuffle+split
        std::vector<Read> all_reps;

        for (const auto& child_json : children_json.as_array()) {
            std::string child_id = child_json.as_string();

            // Load ordered clusters for this child
            std::string clusters_path = clusters_dir + "/" + child_id + "_ordered_clusters.json";
            // Every sub-bin writes this file (even one with a single read), so a missing one means an
            // upstream step failed; skipping it would silently drop that sub-bin's reads from the merge.
            if (!fs::exists(clusters_path)) {
                throw std::runtime_error("missing clusters file " + clusters_path);
            }
            auto child_clusters = load_clusters(clusters_path);

            // Sort cluster keys for deterministic iteration order
            std::vector<std::string> sorted_keys;
            sorted_keys.reserve(child_clusters.size());
            for (const auto& [k, _] : child_clusters) sorted_keys.push_back(k);
            std::sort(sorted_keys.begin(), sorted_keys.end());

            // For each cluster, the rep is at index 0, members are the full list
            for (const auto& cluster_id : sorted_keys) {
                const auto& members = child_clusters[cluster_id];
                if (members.empty()) continue;

                if (cluster_id == "-1") {
                    // Each singleton maps to itself only — don't lump all
                    // singletons into one expansion entry
                    for (const auto& m : members) {
                        JsonValue member_arr = JsonValue::make_array();
                        member_arr.array().push_back(JsonValue(m));
                        parent_expansion[m] = std::move(member_arr);
                    }
                } else {
                    // Build expansion: top K reps each map to all members
                    JsonValue member_arr = JsonValue::make_array();
                    for (const auto& m : members) {
                        member_arr.array().push_back(JsonValue(m));
                    }
                    size_t k = std::min(k_reps, members.size());
                    for (size_t i = 0; i < k; ++i) {
                        // Each of the K reps maps to the full member list
                        JsonValue arr_copy = JsonValue::make_array();
                        for (const auto& m : members) {
                            arr_copy.array().push_back(JsonValue(m));
                        }
                        parent_expansion[members[i]] = std::move(arr_copy);
                    }
                }
            }

            // Collect this child's reps
            std::string reps_path = reps_dir + "/" + child_id + "_reps.fastq";
            if (fs::exists(reps_path)) {
                FastqParser parser(reps_path);
                Read read;
                while (parser.next(read)) {
                    all_reps.push_back(std::move(read));
                }
            }
        }

        std::cout << "  Parent " << parent_id << ": collected " << all_reps.size()
                  << " reps from " << children_json.as_array().size() << " sub-bins\n";

        // Shuffle and split reps for merge iteration 0
        auto sub_bin_ids = shuffle_split_parent(all_reps, parent_id, out_dir, max_bin_size, 42, overlap);

        // Record sub-bin IDs in split JSON
        JsonValue sub_bins_arr = JsonValue::make_array();
        for (const auto& sb : sub_bin_ids) {
            sub_bins_arr.array().push_back(JsonValue(sb));
        }
        merge_sub_bins[parent_id] = std::move(sub_bins_arr);

        // Cache the initial rep count (number of unique representatives)
        initial_rep_counts[parent_id] = JsonValue(static_cast<int>(parent_expansion.size()));

        expansion_maps[parent_id] = std::move(parent_expansion);
    }

    // Assemble manifest
    manifest["parents_to_merge"] = std::move(parents_to_merge);
    manifest["unsplit_clusters"] = std::move(unsplit_clusters);
    // Store a snapshot of the initial expansion maps so convergence checks
    // can always compose from the original (making re-runs idempotent).
    manifest["initial_expansion_maps"] = expansion_maps;  // copy
    manifest["expansion_maps"] = std::move(expansion_maps);
    manifest["merge_sub_bins"] = merge_sub_bins;  // Also store in manifest for reference
    manifest["overlap_factor"] = JsonValue(static_cast<int>(overlap));
    manifest["initial_rep_counts"] = std::move(initial_rep_counts);

    save_json(manifest, out_manifest_path);

    // Write split JSON for iteration 0
    save_json(merge_sub_bins, out_split_json_path);

    std::cout << "Wrote manifest to " << out_manifest_path << "\n";
    std::cout << "Wrote iter 0 split JSON to " << out_split_json_path << "\n";
    std::cout << "  Parents to merge: " << split_parents_obj.size() << "\n";
    std::cout << "  Unsplit bins: " << unsplit_clusters.size() << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --split-json FILE     Input split tracking JSON\n"
              << "  --reps-dir DIR        Directory containing per-bin rep FASTQs\n"
              << "  --clusters-dir DIR    Directory containing per-bin ordered clusters JSONs\n"
              << "  --out-manifest FILE   Output merge manifest JSON\n"
              << "  --out-dir DIR         Output directory for merge sub-bin FASTQs\n"
              << "  --out-split-json FILE Output split JSON for iteration 0\n"
              << "  --max-bin-size INT    Max reads per merge sub-bin (default: 5000)\n"
              << "  --overlap INT         Overlap factor: each read in this many sub-bins (default: 1)\n"
              << "  --k-reps INT          Number of reps per cluster in expansion map (default: 1)\n"
              << "  -h, --help            Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string split_json, reps_dir, clusters_dir, out_manifest, out_dir, out_split_json;
    size_t max_bin_size = 5000;
    size_t overlap = 1;
    size_t k_reps = 1;

    static struct option long_options[] = {
        {"split-json",     required_argument, nullptr, 's'},
        {"reps-dir",       required_argument, nullptr, 'r'},
        {"clusters-dir",   required_argument, nullptr, 'c'},
        {"out-manifest",   required_argument, nullptr, 'o'},
        {"out-dir",        required_argument, nullptr, 'd'},
        {"out-split-json", required_argument, nullptr, 'S'},
        {"max-bin-size",   required_argument, nullptr, 'm'},
        {"overlap",        required_argument, nullptr, 'O'},
        {"k-reps",         required_argument, nullptr, 'k'},
        {"help",           no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "s:r:c:o:d:S:m:O:k:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 's': split_json = optarg; break;
            case 'r': reps_dir = optarg; break;
            case 'c': clusters_dir = optarg; break;
            case 'o': out_manifest = optarg; break;
            case 'd': out_dir = optarg; break;
            case 'S': out_split_json = optarg; break;
            case 'm': max_bin_size = std::stoul(optarg); break;
            case 'O': overlap = std::stoul(optarg); break;
            case 'k': k_reps = std::stoul(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (split_json.empty() || reps_dir.empty() || clusters_dir.empty() ||
        out_manifest.empty() || out_dir.empty() || out_split_json.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::collect_merge_input(split_json, reps_dir, clusters_dir,
                                   out_manifest, out_dir, out_split_json, max_bin_size, overlap, k_reps);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
