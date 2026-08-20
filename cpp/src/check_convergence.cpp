#include "check_convergence.hpp"
#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include "common/merge_utils.hpp"
#include <iostream>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <numeric>
#include <getopt.h>

namespace fs = std::filesystem;

namespace dedup {

// ============================================================================
// Union-Find for overlap reconciliation
// ============================================================================

class UnionFind {
public:
    explicit UnionFind(size_t n) : parent_(n), rank_(n, 0) {
        std::iota(parent_.begin(), parent_.end(), 0);
    }

    size_t find(size_t x) {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];  // path compression
            x = parent_[x];
        }
        return x;
    }

    void unite(size_t a, size_t b) {
        size_t ra = find(a), rb = find(b);
        if (ra == rb) return;
        if (rank_[ra] < rank_[rb]) std::swap(ra, rb);
        parent_[rb] = ra;
        if (rank_[ra] == rank_[rb]) rank_[ra]++;
    }

private:
    std::vector<size_t> parent_;
    std::vector<size_t> rank_;
};

// ============================================================================
// Helper: convert JsonValue object to unordered_map<string, vector<string>>
// ============================================================================

static std::unordered_map<std::string, std::vector<std::string>>
json_to_expansion_map(const JsonValue& json_obj) {
    std::unordered_map<std::string, std::vector<std::string>> result;
    if (json_obj.type() != JsonValue::Object) return result;
    for (const auto& [key, val] : json_obj.as_object()) {
        std::vector<std::string> members;
        for (const auto& m : val.as_array()) {
            members.push_back(m.as_string());
        }
        result[key] = std::move(members);
    }
    return result;
}

static JsonValue expansion_map_to_json(
    const std::unordered_map<std::string, std::vector<std::string>>& exp_map
) {
    JsonValue obj = JsonValue::make_object();
    for (const auto& [key, members] : exp_map) {
        JsonValue arr = JsonValue::make_array();
        for (const auto& m : members) {
            arr.array().push_back(JsonValue(m));
        }
        obj[key] = std::move(arr);
    }
    return obj;
}

// ============================================================================
// Reconcile overlapping clusters (port of Python reconcile_overlapping_clusters)
// ============================================================================

static std::unordered_map<std::string, std::vector<std::string>>
reconcile_overlapping_clusters(
    const std::vector<std::string>& sub_bins,
    const std::string& outdir,
    const std::string& sample,
    int iteration,
    const std::unordered_map<std::string, std::vector<std::string>>& old_exp
) {
    // Step 1: Collect all clusters across all sub-bins
    struct ClusterInfo {
        std::string rep;
        std::vector<std::string> members;
    };
    std::vector<ClusterInfo> all_clusters;

    for (const auto& sb : sub_bins) {
        std::string ordered_path = outdir + "/" + sample + "_merge_iter"
                                   + std::to_string(iteration) + "/" + sb + "_ordered_clusters.json";
        auto iter_clusters = load_clusters(ordered_path);

        // Sort cluster keys for deterministic iteration order
        std::vector<std::string> sorted_keys;
        sorted_keys.reserve(iter_clusters.size());
        for (const auto& [k, _] : iter_clusters) sorted_keys.push_back(k);
        std::sort(sorted_keys.begin(), sorted_keys.end());

        for (const auto& cluster_id : sorted_keys) {
            const auto& members = iter_clusters[cluster_id];
            if (members.empty()) continue;
            if (cluster_id == "-1") {
                // Each singleton is independent
                for (const auto& m : members) {
                    all_clusters.push_back({m, {m}});
                }
            } else {
                all_clusters.push_back({members[0], members});
            }
        }
    }

    if (all_clusters.empty()) return {};

    // Step 2: Build read -> cluster indices mapping
    std::unordered_map<std::string, std::vector<size_t>> read_to_clusters;
    for (size_t idx = 0; idx < all_clusters.size(); ++idx) {
        for (const auto& member : all_clusters[idx].members) {
            read_to_clusters[member].push_back(idx);
        }
    }

    // Step 3: Union-Find
    UnionFind uf(all_clusters.size());
    for (const auto& [_, cluster_indices] : read_to_clusters) {
        for (size_t i = 1; i < cluster_indices.size(); ++i) {
            uf.unite(cluster_indices[0], cluster_indices[i]);
        }
    }

    // Step 4: Group clusters by connected component
    std::unordered_map<size_t, std::vector<size_t>> components;
    for (size_t idx = 0; idx < all_clusters.size(); ++idx) {
        components[uf.find(idx)].push_back(idx);
    }

    // Step 5: For each component, merge members and pick rep.
    // Process components largest-first.
    std::vector<std::vector<size_t>> sorted_components;
    sorted_components.reserve(components.size());
    for (auto& [_, indices] : components) {
        sorted_components.push_back(std::move(indices));
    }
    std::sort(sorted_components.begin(), sorted_components.end(),
        [&](const std::vector<size_t>& a, const std::vector<size_t>& b) {
            size_t sa = 0, sb_size = 0;
            for (size_t i : a) sa += all_clusters[i].members.size();
            for (size_t i : b) sb_size += all_clusters[i].members.size();
            if (sa != sb_size) return sa > sb_size;
            // Deterministic tiebreaker: compare smallest rep name
            return all_clusters[a[0]].rep < all_clusters[b[0]].rep;
        });

    std::unordered_map<std::string, std::vector<std::string>> new_exp;
    std::unordered_set<std::string> seen_expanded;

    for (auto& cluster_indices : sorted_components) {
        // Sort clusters by size (descending) so largest cluster's rep is preferred
        std::sort(cluster_indices.begin(), cluster_indices.end(),
            [&](size_t a, size_t b) {
                if (all_clusters[a].members.size() != all_clusters[b].members.size())
                    return all_clusters[a].members.size() > all_clusters[b].members.size();
                return all_clusters[a].rep < all_clusters[b].rep;  // deterministic tiebreaker
            });

        std::string best_rep = all_clusters[cluster_indices[0]].rep;

        // Merge all unique members across all clusters in this component
        std::unordered_set<std::string> seen;
        std::vector<std::string> merged_members;
        for (size_t cidx : cluster_indices) {
            for (const auto& member : all_clusters[cidx].members) {
                if (seen.insert(member).second) {
                    merged_members.push_back(member);
                }
            }
        }

        // Step 6: Expand through old_exp (compose with previous iterations)
        std::vector<std::string> expanded;
        for (const auto& m : merged_members) {
            auto it = old_exp.find(m);
            if (it != old_exp.end()) {
                for (const auto& orig : it->second) {
                    if (seen_expanded.insert(orig).second) {
                        expanded.push_back(orig);
                    }
                }
            } else {
                if (seen_expanded.insert(m).second) {
                    expanded.push_back(m);
                }
            }
        }

        if (!expanded.empty()) {
            new_exp[best_rep] = std::move(expanded);
        }
    }

    return new_exp;
}

// ============================================================================
// Simple expansion map update (no overlap reconciliation)
// ============================================================================

static std::unordered_map<std::string, std::vector<std::string>>
update_expansion_map_simple(
    const std::vector<std::string>& sub_bins,
    const std::string& outdir,
    const std::string& sample,
    int iteration,
    const std::unordered_map<std::string, std::vector<std::string>>& old_exp
) {
    std::unordered_map<std::string, std::vector<std::string>> new_exp;

    for (const auto& sb : sub_bins) {
        std::string ordered_path = outdir + "/" + sample + "_merge_iter"
                                   + std::to_string(iteration) + "/" + sb + "_ordered_clusters.json";
        auto iter_clusters = load_clusters(ordered_path);

        // Sort cluster keys for deterministic iteration order
        std::vector<std::string> sorted_keys;
        sorted_keys.reserve(iter_clusters.size());
        for (const auto& [k, _] : iter_clusters) sorted_keys.push_back(k);
        std::sort(sorted_keys.begin(), sorted_keys.end());

        for (const auto& cluster_id : sorted_keys) {
            const auto& members = iter_clusters[cluster_id];
            if (members.empty()) continue;
            if (cluster_id == "-1") {
                for (const auto& m : members) {
                    auto it = old_exp.find(m);
                    if (it != old_exp.end()) {
                        new_exp[m] = it->second;
                    } else {
                        new_exp[m] = {m};
                    }
                }
            } else {
                const std::string& rep = members[0];
                std::vector<std::string> expanded;
                std::unordered_set<std::string> seen;
                for (const auto& m : members) {
                    auto it = old_exp.find(m);
                    if (it != old_exp.end()) {
                        for (const auto& orig : it->second) {
                            if (seen.insert(orig).second) {
                                expanded.push_back(orig);
                            }
                        }
                    } else {
                        if (seen.insert(m).second) {
                            expanded.push_back(m);
                        }
                    }
                }
                new_exp[rep] = std::move(expanded);
            }
        }
    }

    return new_exp;
}

// ============================================================================
// Count reads in a FASTQ file
// ============================================================================

static size_t count_reads(const std::string& path) {
    FastqParser parser(path);
    Read read;
    size_t count = 0;
    while (parser.next(read)) {
        ++count;
    }
    return count;
}

// ============================================================================
// Main convergence check logic
// ============================================================================

void check_convergence(const CheckConvergenceConfig& cfg) {
    int iteration = cfg.iteration;
    int next_iteration = iteration + 1;

    // Load manifest
    auto manifest = load_json(cfg.manifest_path);

    // Load current iteration's split JSON (parent -> sub-bin IDs)
    auto current_split = load_json(cfg.current_split);

    // Extract parent lists
    std::vector<std::string> all_parents;
    for (const auto& p : manifest["parents_to_merge"].as_array()) {
        all_parents.push_back(p.as_string());
    }

    std::unordered_map<std::string, int> done_parents;
    if (manifest.has("done_parents")) {
        for (const auto& [k, v] : manifest["done_parents"].as_object()) {
            done_parents[k] = v.as_int();
        }
    }

    // Active parents = all minus already done
    std::vector<std::string> active_parents;
    for (const auto& p : all_parents) {
        if (done_parents.find(p) == done_parents.end()) {
            active_parents.push_back(p);
        }
    }

    std::cout << "Merge iteration " << iteration << ":\n";
    std::cout << "  Total parents: " << all_parents.size() << "\n";
    std::cout << "  Already done: " << done_parents.size() << "\n";
    std::cout << "  Active this iteration: " << active_parents.size() << "\n";
    if (cfg.overlap > 1) {
        std::cout << "  Overlap factor: " << cfg.overlap << "\n";
    }

    // Load previous rep counts
    std::unordered_map<std::string, int> prev_counts;
    if (manifest.has("prev_rep_counts")) {
        for (const auto& [k, v] : manifest["prev_rep_counts"].as_object()) {
            prev_counts[k] = v.as_int();
        }
    }

    // Load initial rep counts (cached by collect_merge_input)
    std::unordered_map<std::string, int> initial_rep_counts;
    if (manifest.has("initial_rep_counts")) {
        for (const auto& [k, v] : manifest["initial_rep_counts"].as_object()) {
            initial_rep_counts[k] = v.as_int();
        }
    }

    // Load done sub-bins tracking
    std::unordered_map<std::string, std::vector<std::string>> done_sub_bins_map;
    if (manifest.has("done_sub_bins")) {
        for (const auto& [k, v] : manifest["done_sub_bins"].as_object()) {
            for (const auto& sb : v.as_array()) {
                done_sub_bins_map[k].push_back(sb.as_string());
            }
        }
    }

    // Load expansion maps
    std::unordered_map<std::string,
                       std::unordered_map<std::string, std::vector<std::string>>> expansion_maps;
    if (manifest.has("expansion_maps")) {
        for (const auto& [k, v] : manifest["expansion_maps"].as_object()) {
            expansion_maps[k] = json_to_expansion_map(v);
        }
    }

    // Load initial expansion maps (for iteration 0 idempotency)
    std::unordered_map<std::string,
                       std::unordered_map<std::string, std::vector<std::string>>> initial_expansion_maps;
    if (manifest.has("initial_expansion_maps")) {
        for (const auto& [k, v] : manifest["initial_expansion_maps"].as_object()) {
            initial_expansion_maps[k] = json_to_expansion_map(v);
        }
    }

    // Track convergence
    std::vector<std::string> still_active;
    std::vector<std::string> newly_done;

    // Next iteration's split JSON
    JsonValue next_split = JsonValue::make_object();

    // Next iteration's output directory
    std::string next_iter_dir = cfg.outdir + "/" + cfg.sample + "_merge_iter" + std::to_string(next_iteration);

    for (const auto& parent_id : active_parents) {
        // Get sub-bins for this parent
        std::vector<std::string> sub_bins;
        if (current_split.has(parent_id)) {
            for (const auto& sb : current_split[parent_id].as_array()) {
                sub_bins.push_back(sb.as_string());
            }
        }

        // 1. Update expansion map from all sub-bins
        // For iteration 0, use initial (pre-reconciliation) expansion map for idempotency
        const auto& old_exp = (iteration == 0 && initial_expansion_maps.count(parent_id))
            ? initial_expansion_maps[parent_id]
            : expansion_maps[parent_id];

        std::unordered_map<std::string, std::vector<std::string>> new_exp;
        if (cfg.overlap > 1) {
            new_exp = reconcile_overlapping_clusters(
                sub_bins, cfg.outdir, cfg.sample, iteration, old_exp);
        } else {
            new_exp = update_expansion_map_simple(
                sub_bins, cfg.outdir, cfg.sample, iteration, old_exp);
        }
        expansion_maps[parent_id] = new_exp;

        // 2. Count current reps
        int curr_count;
        if (cfg.overlap > 1) {
            curr_count = static_cast<int>(new_exp.size());
        } else {
            size_t total = 0;
            for (const auto& sb : sub_bins) {
                std::string reps_path = cfg.outdir + "/" + cfg.sample + "_merge_iter"
                                        + std::to_string(iteration) + "/" + sb + "_reps.fastq";
                total += count_reads(reps_path);
            }
            curr_count = static_cast<int>(total);
        }

        // Previous count
        int prev_count = 0;
        auto pc_it = prev_counts.find(parent_id);
        if (pc_it != prev_counts.end()) {
            prev_count = pc_it->second;
        }

        if (prev_count == 0) {
            // First iteration — use cached initial rep count if available
            auto irc_it = initial_rep_counts.find(parent_id);
            if (irc_it != initial_rep_counts.end()) {
                prev_count = irc_it->second;
            } else {
                // Fallback: count from merge_input FASTQs
                if (cfg.overlap > 1) {
                    std::unordered_set<std::string> seen_ids;
                    std::vector<std::string> init_sub_bins;
                    if (manifest.has("merge_sub_bins") && manifest["merge_sub_bins"].has(parent_id)) {
                        for (const auto& sb : manifest["merge_sub_bins"][parent_id].as_array()) {
                            init_sub_bins.push_back(sb.as_string());
                        }
                    }
                    for (const auto& isb : init_sub_bins) {
                        std::string path = cfg.outdir + "/" + cfg.sample + "_merge_input/" + isb + ".fastq";
                        FastqParser parser(path);
                        Read read;
                        while (parser.next(read)) {
                            seen_ids.insert(read.id);
                        }
                    }
                    prev_count = static_cast<int>(seen_ids.size());
                } else {
                    std::vector<std::string> init_sub_bins;
                    if (manifest.has("merge_sub_bins") && manifest["merge_sub_bins"].has(parent_id)) {
                        for (const auto& sb : manifest["merge_sub_bins"][parent_id].as_array()) {
                            init_sub_bins.push_back(sb.as_string());
                        }
                    }
                    size_t total = 0;
                    for (const auto& isb : init_sub_bins) {
                        std::string path = cfg.outdir + "/" + cfg.sample + "_merge_input/" + isb + ".fastq";
                        total += count_reads(path);
                    }
                    prev_count = static_cast<int>(total);
                }
            }
        }

        // 3. Check convergence
        int tolerance = std::max(5, static_cast<int>(prev_count * cfg.convergence_tolerance));
        int change = std::abs(curr_count - prev_count);

        if (change <= tolerance) {
            newly_done.push_back(parent_id);
            done_parents[parent_id] = iteration;
            done_sub_bins_map[parent_id] = sub_bins;
            std::cout << "  " << parent_id << ": " << prev_count << " -> " << curr_count
                      << " reps (delta=" << change << ", tol=" << tolerance << " -> DONE)\n";
        } else {
            still_active.push_back(parent_id);
            std::cout << "  " << parent_id << ": " << prev_count << " -> " << curr_count
                      << " reps (delta=" << change << ", tol=" << tolerance << ", continuing)\n";
        }

        // Store current count for next iteration
        prev_counts[parent_id] = curr_count;
    }

    // Safety cap: force all remaining active parents to done
    if (iteration >= cfg.max_iterations - 1 && !still_active.empty()) {
        std::cout << "  Safety cap reached (max_iterations=" << cfg.max_iterations
                  << "), forcing convergence\n";
        for (const auto& parent_id : still_active) {
            done_parents[parent_id] = iteration;
            std::vector<std::string> sub_bins;
            if (current_split.has(parent_id)) {
                for (const auto& sb : current_split[parent_id].as_array()) {
                    sub_bins.push_back(sb.as_string());
                }
            }
            done_sub_bins_map[parent_id] = sub_bins;
        }
        newly_done.insert(newly_done.end(), still_active.begin(), still_active.end());
        still_active.clear();
    }

    // 4. For still-active parents: concat reps, shuffle+re-split
    if (!still_active.empty()) {
        fs::create_directories(next_iter_dir);
    }

    for (const auto& parent_id : still_active) {
        std::vector<std::string> sub_bins;
        if (current_split.has(parent_id)) {
            for (const auto& sb : current_split[parent_id].as_array()) {
                sub_bins.push_back(sb.as_string());
            }
        }

        // Collect unique reps
        std::vector<Read> unique_reads;
        if (cfg.overlap > 1) {
            std::unordered_set<std::string> seen_ids;
            for (const auto& sb : sub_bins) {
                std::string reps_path = cfg.outdir + "/" + cfg.sample + "_merge_iter"
                                        + std::to_string(iteration) + "/" + sb + "_reps.fastq";
                FastqParser parser(reps_path);
                Read read;
                while (parser.next(read)) {
                    if (seen_ids.insert(read.id).second) {
                        unique_reads.push_back(std::move(read));
                    }
                }
            }
        } else {
            for (const auto& sb : sub_bins) {
                std::string reps_path = cfg.outdir + "/" + cfg.sample + "_merge_iter"
                                        + std::to_string(iteration) + "/" + sb + "_reps.fastq";
                FastqParser parser(reps_path);
                Read read;
                while (parser.next(read)) {
                    unique_reads.push_back(std::move(read));
                }
            }
        }

        std::cout << "  Re-splitting " << parent_id << " for iteration " << next_iteration
                  << " (" << unique_reads.size() << " reps)...\n";

        // Shuffle and split using shared utility
        auto new_sub_bins = shuffle_split_parent(
            unique_reads, parent_id, next_iter_dir,
            static_cast<size_t>(cfg.max_bin_size), 42,
            static_cast<size_t>(cfg.overlap));

        // Record in next split JSON
        JsonValue sub_bins_arr = JsonValue::make_array();
        for (const auto& sb : new_sub_bins) {
            sub_bins_arr.array().push_back(JsonValue(sb));
        }
        next_split[parent_id] = std::move(sub_bins_arr);
    }

    // 5. Update and save manifest
    // Rebuild expansion_maps as JSON
    JsonValue exp_json = JsonValue::make_object();
    for (const auto& [k, v] : expansion_maps) {
        exp_json[k] = expansion_map_to_json(v);
    }
    manifest["expansion_maps"] = std::move(exp_json);

    // Rebuild done_parents
    JsonValue dp_json = JsonValue::make_object();
    for (const auto& [k, v] : done_parents) {
        dp_json[k] = JsonValue(v);
    }
    manifest["done_parents"] = std::move(dp_json);

    // Rebuild done_sub_bins
    JsonValue dsb_json = JsonValue::make_object();
    for (const auto& [k, v] : done_sub_bins_map) {
        JsonValue arr = JsonValue::make_array();
        for (const auto& sb : v) {
            arr.array().push_back(JsonValue(sb));
        }
        dsb_json[k] = std::move(arr);
    }
    manifest["done_sub_bins"] = std::move(dsb_json);

    // Rebuild prev_rep_counts
    JsonValue prc_json = JsonValue::make_object();
    for (const auto& [k, v] : prev_counts) {
        prc_json[k] = JsonValue(v);
    }
    manifest["prev_rep_counts"] = std::move(prc_json);

    save_json(manifest, cfg.manifest_path);

    // 6. Write outputs
    bool converged = still_active.empty();
    std::string status = converged ? "converged" : "not_converged";

    {
        std::ofstream status_file(cfg.status_out);
        status_file << status << "\n";
        status_file << "iteration=" << iteration << "\n";
        status_file << "active_parents=";
        for (size_t i = 0; i < still_active.size(); ++i) {
            if (i > 0) status_file << ",";
            status_file << still_active[i];
        }
        status_file << "\n";
    }

    // Write next iteration's split JSON
    save_json(next_split, cfg.next_split_out);

    std::cout << "\n  Newly done: " << newly_done.size() << "\n";
    std::cout << "  Still active: " << still_active.size() << "\n";
    std::cout << "  Status: " << status << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --manifest FILE              Merge manifest JSON\n"
              << "  --status-out FILE            Output status file\n"
              << "  --next-split-out FILE        Output next iteration split JSON\n"
              << "  --current-split FILE         Current iteration split JSON\n"
              << "  --outdir DIR                 Output directory\n"
              << "  --sample STR                 Sample name\n"
              << "  --iteration INT              Current iteration number\n"
              << "  --max-iterations INT          Maximum merge iterations\n"
              << "  --max-bin-size INT           Max reads per sub-bin\n"
              << "  --convergence-tolerance F    Convergence tolerance (default: 0.005)\n"
              << "  --overlap INT                Overlap factor (default: 1)\n"
              << "  -h, --help                   Show this help\n";
}

int main(int argc, char* argv[]) {
    dedup::CheckConvergenceConfig cfg;
    cfg.convergence_tolerance = 0.005;
    cfg.overlap = 1;

    static struct option long_options[] = {
        {"manifest",               required_argument, nullptr, 'M'},
        {"status-out",             required_argument, nullptr, 's'},
        {"next-split-out",         required_argument, nullptr, 'n'},
        {"current-split",          required_argument, nullptr, 'c'},
        {"outdir",                 required_argument, nullptr, 'o'},
        {"sample",                 required_argument, nullptr, 'S'},
        {"iteration",              required_argument, nullptr, 'i'},
        {"max-iterations",         required_argument, nullptr, 'I'},
        {"max-bin-size",           required_argument, nullptr, 'm'},
        {"convergence-tolerance",  required_argument, nullptr, 't'},
        {"overlap",                required_argument, nullptr, 'O'},
        {"help",                   no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "M:s:n:c:o:S:i:I:m:t:O:h",
                              long_options, nullptr)) != -1) {
        switch (opt) {
            case 'M': cfg.manifest_path = optarg; break;
            case 's': cfg.status_out = optarg; break;
            case 'n': cfg.next_split_out = optarg; break;
            case 'c': cfg.current_split = optarg; break;
            case 'o': cfg.outdir = optarg; break;
            case 'S': cfg.sample = optarg; break;
            case 'i': cfg.iteration = std::stoi(optarg); break;
            case 'I': cfg.max_iterations = std::stoi(optarg); break;
            case 'm': cfg.max_bin_size = std::stoi(optarg); break;
            case 't': cfg.convergence_tolerance = std::stod(optarg); break;
            case 'O': cfg.overlap = std::stoi(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (cfg.manifest_path.empty() || cfg.status_out.empty() ||
        cfg.next_split_out.empty() || cfg.current_split.empty() ||
        cfg.outdir.empty() || cfg.sample.empty()) {
        std::cerr << "Error: Required options missing\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::check_convergence(cfg);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
