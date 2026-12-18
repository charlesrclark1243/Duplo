#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <unordered_set>
#include <unordered_map>
#include <vector>
#include <string>
#include <functional>
#include <algorithm>
#include <getopt.h>
#include <stdexcept>
#include <edlib.h>

namespace fs = std::filesystem;

// ============================================================================
// Anchor helpers for the endpoint filter's emission mode.
// Each clustered read contributes one fixed-length anchor record (first + last
// anchor_len bases), which the normal capped/iterative clustering machinery
// (split_bins -> similarity_cluster -> select_reps -> merge_loop) then partitions
// exactly as it does for reads. Reference-free analog of coordinate dedup for
// same-locus, boundary-offset fragments.
// ============================================================================
namespace {

double anchor_identity(const std::string& a, const std::string& b) {
    if (a.empty() || b.empty()) return 0.0;
    int mx = static_cast<int>(std::max(a.size(), b.size()));
    EdlibAlignResult r = edlibAlign(a.c_str(), static_cast<int>(a.size()),
                                    b.c_str(), static_cast<int>(b.size()),
                                    edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0));
    double id = (r.status == EDLIB_STATUS_OK && r.editDistance >= 0)
                    ? 1.0 - static_cast<double>(r.editDistance) / mx : 0.0;
    edlibFreeAlignResult(r);
    return id;
}

// Whole-read edit distance (global), for --orient-whole-read. Ablation only (2026-11-17).
int whole_read_distance(const std::string& a, const std::string& b) {
    EdlibAlignResult r = edlibAlign(a.c_str(), static_cast<int>(a.size()),
                                    b.c_str(), static_cast<int>(b.size()),
                                    edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0));
    int d = (r.status == EDLIB_STATUS_OK && r.editDistance >= 0)
                ? r.editDistance : static_cast<int>(std::max(a.size(), b.size()));
    edlibFreeAlignResult(r);
    return d;
}

// Reverse-complement (no trimming): a reverse-strand read is the same molecule read
// from the other end, so flipping it lets both strands share one anchor frame.
std::string reverse_complement(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        switch (s[s.size()-1-i]) {
            case 'A': case 'a': r[i]='T'; break;
            case 'T': case 't': r[i]='A'; break;
            case 'C': case 'c': r[i]='G'; break;
            case 'G': case 'g': r[i]='C'; break;
            default:            r[i]='N'; break;
        }
    }
    return r;
}


}  // anonymous namespace

namespace dedup {

// Load the sequences of every multi-member cluster member. All reads share one frame (the
// trimmed FASTQ), so every member is judgeable on anchors.
void load_cluster_sequences(
    const std::unordered_map<std::string, std::vector<std::string>>& clusters,
    const std::string& reads_path,
    std::unordered_set<std::string>& needed,
    std::unordered_map<std::string, std::string>& seqs
) {
    // Only cluster members need sequences; bound memory by collecting that set first.
    for (const auto& [label, members] : clusters) {
        if (label == "-1" || members.size() < 2) continue;
        for (const auto& r : members) needed.insert(r);
    }

    if (!reads_path.empty()) {
        FastqParser parser(reads_path);
        Read read;
        while (parser.next(read)) {
            if (needed.count(read.id)) seqs.emplace(read.id, read.sequence);
        }
    }

    std::cout << "End-anchor sequences: " << seqs.size() << " loaded ("
              << needed.size() << " cluster members)\n";
    if (needed.size() > seqs.size()) {
        std::cerr << "Warning: " << (needed.size() - seqs.size())
                  << " cluster members had no sequence in the reads FASTQ\n";
    }
}

// ============================================================================
// Anchor emission for the endpoint filter.
//
// Reads a clusters JSON (the PRE-split clusters) plus the reads, and writes one fixed-length
// anchor record per cluster member. Those records are then clustered by the ordinary capped
// split-and-iterate machinery -- the same scripts and binaries similarity clustering uses,
// differing only in that the anchor pass scores edges with edlib instead of dashing2 Jaccard.
//
// This is deliberately a separate entry point rather than a side effect of manifest expansion:
// the endpoint filter is its own pipeline stage, so it must be able to start from a clusters
// file on disk.
// ============================================================================
void emit_anchor_records(
    const std::unordered_map<std::string, std::vector<std::string>>& clusters,
    const std::string& reads_path,
    int anchor_len,
    double anchor_threshold,
    const std::string& out_bins_dir,      // one FASTQ per cluster, named <cluster_id>.fastq
    const std::string& out_bins_json,     // {cluster_id: [{read_id, read_length}, ...]}
    const std::string& emit_exempt_path,
    bool orient_whole_read
) {
    std::unordered_set<std::string> needed;
    std::unordered_map<std::string, std::string> seqs;
    load_cluster_sequences(clusters, reads_path, needed, seqs);

    // One bin PER CLUSTER -- the exact analogue of length_cluster for the read chain.
    //
    // This is the whole point of the stage. Reads are pre-grouped by length before any all-pairs
    // work, and split_bins then caps only the bins that are too big. Anchors must be pre-grouped
    // by the grouping that already exists for them, which is cluster membership: the split only
    // ever SUBDIVIDES a cluster, so comparing anchors from different clusters is work whose
    // result can never be used.
    //
    // Pooling every anchor into one bin instead (the previous version here) made the cap the only
    // grouping rule, so every bin was an arbitrary slice of the whole sample: 18.4 billion pairs
    // instead of 131 million on the 1M acc090 set -- 141x -- and it scattered single clusters
    // across 16 sub-bins for the merge loop to laboriously reassemble.
    //
    // Orientation is decided per cluster against that cluster's first member, exactly as
    // split_one does, and only flips on real evidence (rev beats fwd AND clears the threshold).
    // A frame-free min(cat, revcomp(cat)) key is NOT equivalent: it is a knife-edge on the first
    // differing base, so two noisy copies of one molecule can land on opposite sides and their
    // records become reverse complements.
    fs::create_directories(out_bins_dir);
    const std::string qual(static_cast<size_t>(2 * anchor_len), 'I');

    std::ofstream ex;
    if (!emit_exempt_path.empty()) ex.open(emit_exempt_path);

    // Deterministic bin order: cluster labels are sorted, and members within a bin are sorted,
    // so the emitted FASTQs (and hence downstream clustering) do not depend on hash order.
    std::vector<std::string> labels;
    labels.reserve(clusters.size());
    for (const auto& [label, members] : clusters)
        if (label != "-1" && members.size() >= 2) labels.push_back(label);
    std::sort(labels.begin(), labels.end());

    std::ostringstream bins_json;
    bins_json << "{";
    bool first_bin = true;
    size_t emitted = 0, exempt_count = 0, flipped = 0, bins = 0;

    for (const auto& label : labels) {
        const auto& members = clusters.at(label);

        // Reference frame = first member of this cluster that has a usable sequence.
        std::string ref_f, ref_l, ref_seq;
        for (const auto& r : members) {
            auto it = seqs.find(r);
            if (it != seqs.end() && static_cast<int>(it->second.size()) >= anchor_len) {
                ref_seq = it->second;
                ref_f = it->second.substr(0, anchor_len);
                ref_l = it->second.substr(it->second.size() - anchor_len);
                break;
            }
        }

        std::vector<std::string> ids;
        std::vector<std::string> keys;
        for (const auto& r : members) {
            auto it = seqs.find(r);
            if (ref_f.empty() || it == seqs.end() ||
                static_cast<int>(it->second.size()) < anchor_len) {
                if (ex.is_open()) ex << r << "\n";
                ++exempt_count;
                continue;
            }
            const std::string& sq = it->second;
            std::string ff = sq.substr(0, anchor_len);
            std::string fl = sq.substr(sq.size() - anchor_len);
            std::string rcs = reverse_complement(sq);
            std::string rf = rcs.substr(0, anchor_len);
            std::string rl = rcs.substr(rcs.size() - anchor_len);
            bool flip;
            if (orient_whole_read) {
                // Ablation: orient by the whole read against the cluster's reference read, not by
                // the 30 bp anchors, so copies sequenced from opposite strands share one frame.
                flip = whole_read_distance(rcs, ref_seq) < whole_read_distance(sq, ref_seq);
            } else {
                double fwd = std::min(anchor_identity(ff, ref_f), anchor_identity(fl, ref_l));
                double rev = std::min(anchor_identity(rf, ref_f), anchor_identity(rl, ref_l));
                flip = rev > fwd && rev >= anchor_threshold;
            }
            std::string a, b;
            if (flip) { a = rf; b = rl; ++flipped; }
            else      { a = ff; b = fl; }
            ids.push_back(r);
            keys.push_back(a + b);
        }

        if (ids.size() < 2) {
            // Nothing to split: a bin of one cannot produce an edge. Its member keeps its
            // cluster because apply_anchor_split leaves reads with no community as-is.
            continue;
        }

        std::ofstream fq(out_bins_dir + "/" + label + ".fastq");
        if (!first_bin) bins_json << ",";
        first_bin = false;
        bins_json << "\"" << label << "\":[";
        for (size_t i = 0; i < ids.size(); ++i) {
            fq << "@" << ids[i] << "\n" << keys[i] << "\n+\n" << qual << "\n";
            if (i) bins_json << ",";
            bins_json << "{\"read_id\":\"" << ids[i] << "\",\"read_length\":"
                      << keys[i].size() << "}";
            ++emitted;
        }
        bins_json << "]";
        ++bins;
    }
    bins_json << "}";

    std::ofstream bj(out_bins_json);
    bj << bins_json.str();
    bj.close();

    std::cout << "Anchor emission: " << bins << " cluster bins, " << emitted << " records ("
              << (2 * anchor_len) << "bp), "
              << exempt_count << " exempt, " << flipped << " reverse-oriented\n";
}

// ============================================================================
// Apply anchor communities to the pre-split clusters (staged end-anchor split).
//
//   two reads stay together  <=>  they were already co-clustered
//                                 AND their anchors agree in EVERY partition
//
// Passing one community file reproduces the single-record split; passing one per end makes the
// agreement a per-end AND. The split only ever subdivides an existing cluster, never merges
// across clusters, so the expensive comparison stays inside the size-capped anchor pipeline.
//
// Reads with no usable anchor (too short, mixed trim frame, or absent from a partition) have no
// evidence to judge, so they join their cluster's largest surviving sub-group rather than being
// stranded as singletons -- the same "retain edges to every member" fallback split_one uses.
// ============================================================================
void apply_anchor_split(
    const std::string& presplit_path,
    const std::vector<std::string>& community_paths,
    const std::string& exempt_path,
    const std::string& out_clusters_path
) {
    auto presplit = load_clusters(presplit_path);

    // read -> composite key across partitions. A read absent from ANY partition is unanchored:
    // it must never match on the partitions that happen to contain it.
    std::vector<std::unordered_map<std::string, std::string>> parts;
    parts.reserve(community_paths.size());
    for (const auto& p : community_paths) {
        std::unordered_map<std::string, std::string> m;
        for (const auto& [label, members] : load_clusters(p)) {
            const bool singleton_bucket = (label == "-1");
            for (const auto& r : members) {
                // Anchor singletons are each their own community, so they can never be the
                // reason two reads stay together.
                m[r] = singleton_bucket ? ("s" + r) : ("c" + label);
            }
        }
        parts.push_back(std::move(m));
    }

    std::unordered_set<std::string> exempt;
    if (!exempt_path.empty()) {
        std::ifstream ex(exempt_path);
        std::string line;
        while (std::getline(ex, line)) {
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back())))
                line.pop_back();
            if (!line.empty()) exempt.insert(line);
        }
    }

    std::unordered_map<std::string, std::vector<std::string>> out;
    std::vector<std::string> singletons;
    if (auto it = presplit.find("-1"); it != presplit.end()) singletons = it->second;
    int next_id = 0;
    size_t n_subdivided = 0, n_in = 0;

    // Deterministic cluster order: presplit is an unordered_map, and cluster ids are assigned
    // sequentially below, so iterating in hash order would renumber output between runs.
    std::vector<std::string> labels;
    labels.reserve(presplit.size());
    for (const auto& [label, _] : presplit) if (label != "-1") labels.push_back(label);
    std::sort(labels.begin(), labels.end());

    for (const auto& label : labels) {
        const auto& members = presplit[label];
        ++n_in;
        if (members.size() < 2) {
            singletons.insert(singletons.end(), members.begin(), members.end());
            continue;
        }

        // Group by composite key, preserving first-appearance order so the tie-break below is
        // reproducible rather than hash-dependent.
        std::unordered_map<std::string, size_t> key_to_group;
        std::vector<std::vector<std::string>> groups;
        std::vector<std::string> unanchored;
        for (const auto& r : members) {
            if (exempt.count(r)) { unanchored.push_back(r); continue; }
            std::string key;
            bool complete = true;
            for (const auto& part : parts) {
                auto it = part.find(r);
                if (it == part.end()) { complete = false; break; }
                key += it->second;
                key += '\x01';                 // separator that cannot occur in a read id
            }
            if (!complete) { unanchored.push_back(r); continue; }
            auto [pos, inserted] = key_to_group.emplace(key, groups.size());
            if (inserted) groups.emplace_back();
            groups[pos->second].push_back(r);
        }

        if (groups.empty()) {
            // No anchor evidence anywhere in this cluster: leave it exactly as it was.
            out[std::to_string(next_id++)] = members;
            continue;
        }

        std::stable_sort(groups.begin(), groups.end(),
                         [](const auto& a, const auto& b) { return a.size() > b.size(); });
        if (!unanchored.empty())
            groups[0].insert(groups[0].end(), unanchored.begin(), unanchored.end());

        if (groups.size() > 1) ++n_subdivided;
        for (auto& g : groups) {
            if (g.size() >= 2) out[std::to_string(next_id++)] = std::move(g);
            else singletons.insert(singletons.end(), g.begin(), g.end());
        }
    }

    if (!singletons.empty()) out["-1"] = std::move(singletons);
    save_clusters(out, out_clusters_path);

    std::cout << "apply_anchor_split: " << n_in << " clusters in -> " << next_id
              << " clusters out (" << n_subdivided << " were subdivided), "
              << (out.count("-1") ? out["-1"].size() : 0) << " singletons, "
              << exempt.size() << " exempt reads\n";
}

void assemble_final_clusters(
    const std::string& manifest_path,
    const std::string& out_clusters_path
) {
    auto manifest = load_json(manifest_path);

    std::unordered_map<std::string, std::vector<std::string>> final_clusters;
    std::vector<std::string> all_singletons;
    std::unordered_set<std::string> seen_reads;  // Global dedup across all clusters
    int next_cluster_id = 0;

    // 1. Add unsplit bin clusters directly
    if (manifest.has("unsplit_clusters")) {
        const auto& unsplit = manifest["unsplit_clusters"].as_object();
        for (const auto& [bin_id, bin_clusters_json] : unsplit) {
            for (const auto& [cluster_id, members_json] : bin_clusters_json.as_object()) {
                std::vector<std::string> members;
                for (const auto& m : members_json.as_array()) {
                    members.push_back(m.as_string());
                }

                if (cluster_id == "-1") {
                    // Singletons
                    for (const auto& m : members) {
                        all_singletons.push_back(m);
                    }
                } else if (members.size() == 1) {
                    all_singletons.push_back(members[0]);
                } else {
                    final_clusters[std::to_string(next_cluster_id++)] = std::move(members);
                }
            }
        }
    }

    // 2. Process merged parents: expand rep clusters → original reads
    //    Each parent converged at a different iteration, stored in done_parents.
    if (manifest.has("parents_to_merge") && manifest.has("expansion_maps")) {
        const auto& parents = manifest["parents_to_merge"].as_array();
        const auto& expansion_maps = manifest["expansion_maps"].as_object();

        // Overlapping sub-bins are required: with overlap > 1 the reconciled expansion map is
        // the ground truth, which is the only assembly strategy implemented here. A manifest
        // written with overlap 1 would need the ordered_clusters files instead, so refuse it
        // rather than silently dropping reads.
        int overlap_factor = 1;
        if (manifest.has("overlap_factor")) {
            overlap_factor = manifest["overlap_factor"].as_int();
        }
        if (overlap_factor <= 1) {
            throw std::runtime_error(
                "manifest has overlap_factor=" + std::to_string(overlap_factor) +
                "; this build requires overlapping merge sub-bins (overlap_factor > 1)");
        }

        // Read done_parents to find each parent's converged iteration
        const auto* done_parents_ptr = manifest.has("done_parents")
            ? &manifest["done_parents"].as_object()
            : nullptr;

        for (const auto& parent_json : parents) {
            std::string parent_id = parent_json.as_string();

            // Determine which iteration this parent converged at
            int conv_iter = 0;
            if (done_parents_ptr) {
                auto it = done_parents_ptr->find(parent_id);
                if (it != done_parents_ptr->end()) {
                    conv_iter = it->second.as_int();
                }
            }

            // Get expansion map for this parent
            auto exp_it = expansion_maps.find(parent_id);
            // collect_merge_input writes an expansion map for every split parent; without it, the
            // parent's reads could not be expanded back and would silently be lost.
            if (exp_it == expansion_maps.end()) {
                throw std::runtime_error("missing expansion map for parent " + parent_id);
            }
            const auto& exp_map = exp_it->second.as_object();

            if (overlap_factor > 1) {
                // With overlapping sub-bins, the reconciled expansion map
                // IS the ground truth. Each key is a final representative,
                // each value is the complete list of original reads in that
                // cluster. Using ordered_clusters files would cause duplicate
                // reps across sub-bins to be silently dropped.
                //
                // Deduplicate reads across expansion map entries as a safety
                // net against upstream corruption (e.g., non-idempotent
                // manifest updates from re-runs).
                size_t total_entries = exp_map.size();
                size_t dup_count = 0;
                for (const auto& [rep_id, members_json] : exp_map) {
                    std::vector<std::string> members;
                    for (const auto& m : members_json.as_array()) {
                        std::string read_id = m.as_string();
                        if (seen_reads.insert(read_id).second) {
                            members.push_back(read_id);
                        } else {
                            ++dup_count;
                        }
                    }

                    if (members.empty()) {
                        continue;
                    } else if (members.size() <= 1) {
                        all_singletons.push_back(members[0]);
                    } else {
                        final_clusters[std::to_string(next_cluster_id++)] = std::move(members);
                    }
                }

                std::cout << "  " << parent_id << ": converged at iter " << conv_iter
                          << " (overlap=" << overlap_factor
                          << "), " << total_entries << " expansion map entries";
                if (dup_count > 0) {
                    std::cerr << "\n  WARNING: " << parent_id << " had "
                              << dup_count << " duplicate reads in expansion map\n";
                    std::cout << " (" << dup_count << " duplicates removed)";
                }
                std::cout << "\n";
            }
        }
    }

    // Add singletons as cluster -1
    if (!all_singletons.empty()) {
        final_clusters["-1"] = std::move(all_singletons);
    }

    // Write final clusters
    save_clusters(final_clusters, out_clusters_path);

    size_t non_singleton = final_clusters.size() - (final_clusters.count("-1") ? 1 : 0);
    size_t singleton_count = final_clusters.count("-1") ? final_clusters["-1"].size() : 0;
    size_t total_reads = 0;
    for (const auto& [_, members] : final_clusters) {
        total_reads += members.size();
    }
    std::cout << "Final assembly complete!\n";
    std::cout << "  Clusters: " << non_singleton << "\n";
    std::cout << "  Singletons: " << singleton_count << "\n";
    std::cout << "  Total reads in clusters: " << total_reads << "\n";
    std::cout << "  Unique reads tracked: " << seen_reads.size() << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "\nAssemble mode (expand a merge manifest into final clusters):\n"
              << "  --manifest FILE      Input merge manifest JSON\n"
              << "  --out-clusters FILE  Output final clusters JSON\n"
              << "\nEndpoint filter modes (start from a clusters JSON, not a manifest):\n"
              << "  Emit:  --presplit FILE --reads FILE --emit-bins-dir DIR --emit-bins-json FILE\n"
              << "         [--anchor-len INT] [--anchor-threshold F] [--emit-exempt FILE]\n"
              << "         Writes ONE bin per cluster (the length_cluster analogue), so split_bins\n"
              << "         caps only oversized clusters and all-pairs work stays cluster-local.\n"
              << "         Each record is the read's first and last anchor-len bases concatenated.\n"
              << "  --anchor-len INT     Anchor length in bases (default: 30)\n"
              << "  --anchor-threshold F Min anchor identity to flip a read's orientation\n"
              << "                       into its cluster's frame (default: 0.5)\n"
              << "  --emit-exempt FILE   Write ids that cannot be anchored (too short)\n"
              << "  --orient-whole-read  Ablation: orient each read by whole-read edit distance to its\n"
              << "                       cluster's reference read instead of by its anchors\n"
              << "\n  Apply: --presplit FILE --apply-communities LIST --out-clusters FILE\n"
              << "  --apply-communities L  Comma-separated anchor community JSONs;\n"
              << "                       reads stay together only if they agree in ALL of them\n"
              << "  --presplit FILE      Clusters JSON to subdivide\n"
              << "  --exempt FILE        Ids with no usable anchor (join the largest sub-group)\n"
              << "  -h, --help           Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string manifest, out_clusters, reads;
    std::string emit_exempt, emit_bins_dir, emit_bins_json;
    std::string apply_communities, presplit, exempt_in;
    int anchor_len = 30;
    double anchor_threshold = 0.5;
    bool orient_whole_read = false;

    static struct option long_options[] = {
        {"manifest",         required_argument, nullptr, 'm'},
        {"out-clusters",     required_argument, nullptr, 'o'},
        {"reads",            required_argument, nullptr, 'r'},
        {"anchor-len",       required_argument, nullptr, 'Z'},
        {"anchor-threshold", required_argument, nullptr, 'W'},
        {"emit-bins-dir",    required_argument, nullptr, 'E'},
        {"emit-exempt",      required_argument, nullptr, 'X'},
        {"emit-bins-json",   required_argument, nullptr, '1'},
        {"apply-communities",  required_argument, nullptr, 'A'},
        {"presplit",           required_argument, nullptr, 'P'},
        {"exempt",             required_argument, nullptr, 'x'},
        {"orient-whole-read", no_argument,      nullptr, 'O'},
        {"help",             no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "m:o:r:Z:W:E:X:1:A:P:x:Oh", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'm': manifest = optarg; break;
            case 'o': out_clusters = optarg; break;
            case 'r': reads = optarg; break;
            case 'Z': anchor_len = std::stoi(optarg); break;
            case 'W': anchor_threshold = std::stod(optarg); break;
            case 'E': emit_bins_dir = optarg; break;
            case 'X': emit_exempt = optarg; break;
            case '1': emit_bins_json = optarg; break;
            case 'A': apply_communities = optarg; break;
            case 'P': presplit = optarg; break;
            case 'x': exempt_in = optarg; break;
            case 'O': orient_whole_read = true; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    // Emit mode: the endpoint filter's first step. Starts from a clusters JSON, not a manifest,
    // because the filter is its own pipeline stage rather than a side effect of assembly.
    if (!emit_bins_dir.empty()) {
        if (presplit.empty() || reads.empty() || emit_bins_json.empty()) {
            std::cerr << "Error: --emit-bins-dir requires --presplit, --reads, --emit-bins-json\n";
            return 1;
        }
        try {
            auto clusters = dedup::load_clusters(presplit);
            dedup::emit_anchor_records(clusters, reads, anchor_len, anchor_threshold,
                                       emit_bins_dir, emit_bins_json, emit_exempt, orient_whole_read);
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
            return 1;
        }
        return 0;
    }

    // Apply mode subdivides an existing clusters JSON; it never touches a merge manifest.
    if (!apply_communities.empty()) {
        if (presplit.empty() || out_clusters.empty()) {
            std::cerr << "Error: --apply-communities requires --presplit and --out-clusters\n";
            return 1;
        }
        std::vector<std::string> comms;
        std::stringstream ss(apply_communities);
        std::string item;
        while (std::getline(ss, item, ',')) if (!item.empty()) comms.push_back(item);
        try {
            dedup::apply_anchor_split(presplit, comms, exempt_in, out_clusters);
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
            return 1;
        }
        return 0;
    }

    if (manifest.empty() || out_clusters.empty()) {
        std::cerr << "Error: --manifest and --out-clusters are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::assemble_final_clusters(manifest, out_clusters);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
