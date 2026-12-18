#include "similarity_cluster.hpp"
#include "common/fastq_parser.hpp"
#include "common/json_utils.hpp"
#include <edlib.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <filesystem>
#include <chrono>
#include <ctime>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <stdexcept>
#include <thread>
#include <sys/wait.h>
#include <stack>
#include <unordered_set>
#include <getopt.h>
#include <omp.h>
#include <igraph.h>
#include <libleidenalg/GraphHelper.h>          // the C++ library Python leidenalg wraps
#include <libleidenalg/CPMVertexPartition.h>
#include <libleidenalg/Optimiser.h>

namespace fs = std::filesystem;

namespace dedup {

// ============================================================================
// DFS-based Connected Components Implementation
// ============================================================================

DFSConnectedComponents::DFSConnectedComponents(size_t n)
    : n_(n), adj_(n), visited_(n, false) {}

void DFSConnectedComponents::add_edge(int x, int y) {
    if (x == y) return;  // No self-loops
    adj_[x].push_back(y);
    adj_[y].push_back(x);
}

// Iterative DFS using a stack to avoid stack overflow on large bins
void DFSConnectedComponents::dfs(int start, std::vector<int>& component) {
    std::stack<int> stack;
    stack.push(start);
    while (!stack.empty()) {
        int node = stack.top();
        stack.pop();

        if (visited_[node]) continue;
        visited_[node] = true;

        component.push_back(node);
        for (int neighbor : adj_[node]) {
            if (!visited_[neighbor]) stack.push(neighbor);
        }
    }
}

std::vector<std::vector<int>> DFSConnectedComponents::get_components() {
    std::vector<std::vector<int>> components;

    // Reset visited array
    std::fill(visited_.begin(), visited_.end(), false);

    for (size_t i = 0; i < n_; ++i) {
        if (!visited_[i]) {
            std::vector<int> component;
            dfs(static_cast<int>(i), component);
            components.push_back(std::move(component));
        }
    }

    return components;
}

// ============================================================================
// SourmashRunner Implementation
// ============================================================================

SourmashRunner::SourmashRunner(int kmer_size, int target_kmers, double jaccard_threshold)
    : kmer_size_(kmer_size), target_kmers_(target_kmers), jaccard_threshold_(jaccard_threshold) {}

// Run dashing2: sketch + exhaustive pairwise comparison in a single invocation.
// Uses FullSetSketch (--full) for accurate Jaccard estimates.
// Exhaustive mode uses less memory and is faster than LSH for typical bin sizes.
int SourmashRunner::run_dashing2(const std::string& fasta_path,
                                  const std::string& output_path,
                                  int threads) const {
    std::ostringstream cmd;
    cmd << "dashing2 sketch"
        << " --parse-by-seq"
        << " --full"
        << " --seed 42"
        << " -k " << kmer_size_
        << " -S " << target_kmers_
        << " -p " << threads
        << " --cmpout '" << output_path << "'"
        << " '" << fasta_path << "'"
        << " 2>'" << output_path << ".err'";   // kept, so a failure can be diagnosed

    return std::system(cmd.str().c_str());
}

// Human-readable reason for a non-zero std::system status.
static std::string describe_status(int status) {
    if (status == -1) return "could not be started";
    if (WIFSIGNALED(status)) return "was killed by signal " + std::to_string(WTERMSIG(status));
    if (WIFEXITED(status)) {
        int code = WEXITSTATUS(status);
        if (code > 128) return "was killed by signal " + std::to_string(code - 128) + " (exit " + std::to_string(code) + ")";
        return "exited with status " + std::to_string(code);
    }
    return "failed (status " + std::to_string(status) + ")";
}

// ============================================================================
// EdlibAligner Implementation
// ============================================================================

std::vector<EdlibAligner::Result> EdlibAligner::align_pair(
    const std::string& query_id,
    const std::string& ref_id,
    const std::string& query_seq,
    const std::string& ref_seq
) const {
    std::vector<Result> results;

    // Self-alignment: perfect identity
    if (query_id == ref_id) {
        results.push_back({query_id, ref_id, 1.0});
        return results;
    }

    // Edit-distance cap for edlib early exit, as a fraction of the longer sequence. It exists
    // only to let edlib short-circuit clearly-unrelated pairs, so it must stay at or above the
    // edge floor's own edit budget: a pair the threshold would accept must never be rejected
    // before the threshold is applied.
    //
    // A flat 0.30 was used here for full-length reads, where the ANI floor is high and 30% is
    // comfortably slack (Nanopore ~5-15% raw error). The endpoint filter breaks that
    // assumption: it compares 60bp anchor records at a 0.5 floor, i.e. an edit budget of 30,
    // while the flat cap allowed only 18 -- silently turning a 0.50 threshold into 0.70 and
    // discarding 36% of legitimate anchor edges. Callers therefore pass (1 - edge_floor).
    size_t max_len_bp = std::max(query_seq.size(), ref_seq.size());
    int max_k = static_cast<int>(max_edit_frac_ * static_cast<double>(max_len_bp));
    if (max_k < 1) max_k = 1;

    // Run edlib global alignment (NW mode). EDLIB_TASK_DISTANCE only: the indel-aware ANI
    // below needs the edit distance alone, so there is no reason to pay for the traceback
    // and alignment path that EDLIB_TASK_PATH computes.
    EdlibAlignResult result = edlibAlign(
        query_seq.c_str(), static_cast<int>(query_seq.size()),
        ref_seq.c_str(), static_cast<int>(ref_seq.size()),
        edlibNewAlignConfig(max_k, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0)
    );

    // Ablation only: also try the reference's reverse complement and keep the better alignment.
    if (both_orientations_) {
        std::string rc(ref_seq.rbegin(), ref_seq.rend());
        for (char& c : rc) {
            switch (c) {
                case 'A': c = 'T'; break; case 'T': c = 'A'; break;
                case 'C': c = 'G'; break; case 'G': c = 'C'; break;
                case 'a': c = 't'; break; case 't': c = 'a'; break;
                case 'c': c = 'g'; break; case 'g': c = 'c'; break;
                default: break;
            }
        }
        EdlibAlignResult rev = edlibAlign(
            query_seq.c_str(), static_cast<int>(query_seq.size()),
            rc.c_str(), static_cast<int>(rc.size()),
            edlibNewAlignConfig(max_k, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0)
        );
        const bool fwd_ok = result.status == EDLIB_STATUS_OK && result.editDistance != -1;
        const bool rev_ok = rev.status == EDLIB_STATUS_OK && rev.editDistance != -1;
        if (rev_ok && (!fwd_ok || rev.editDistance < result.editDistance)) {
            edlibFreeAlignResult(result);
            result = rev;
        } else {
            edlibFreeAlignResult(rev);
        }
    }

    if (result.status != EDLIB_STATUS_OK || result.editDistance == -1) {
        results.push_back({query_id, ref_id, 0.0});
        results.push_back({ref_id, query_id, 0.0});
        edlibFreeAlignResult(result);
        return results;
    }

    // Indel-aware ANI = 1 - editDistance / max(len). Penalizes indels (they add to the
    // edit distance) rather than discarding them like matches/(matches+mismatches) does.
    // Symmetric in query/ref, matching the single-row edge rule in the clusterer.
    double ani = std::max(0.0, 1.0 - static_cast<double>(result.editDistance) / static_cast<double>(max_len_bp));

    edlibFreeAlignResult(result);

    // Return results for BOTH directions
    results.push_back({query_id, ref_id, ani});
    results.push_back({ref_id, query_id, ani});

    return results;
}

// ============================================================================
// ConnectedComponentsClusterer Implementation
// ============================================================================

ConnectedComponentsClusterer::ConnectedComponentsClusterer(double ani_threshold)
    : ani_threshold_(ani_threshold) {}

std::unordered_map<std::string, int> ConnectedComponentsClusterer::cluster(
    const std::string& sparse_csv_path,
    const std::vector<std::string>& seq_ids
) const {
    // Build ID to index mapping
    std::unordered_map<std::string, size_t> id_to_idx;
    for (size_t i = 0; i < seq_ids.size(); ++i) {
        id_to_idx[seq_ids[i]] = i;
    }

    // Initialize DFS-based connected components
    DFSConnectedComponents cc(seq_ids.size());

    // Parse sparse CSV and build graph edges
    std::ifstream file(sparse_csv_path);
    if (!file.is_open()) {
        // No metrics file - all singletons
        std::unordered_map<std::string, int> labels;
        for (size_t i = 0; i < seq_ids.size(); ++i) {
            labels[seq_ids[i]] = static_cast<int>(i);
        }
        return labels;
    }

    // Indel-aware ANI (1 - editDistance/max(len)) is symmetric, so a single row per
    // pair suffices: add an undirected edge whenever it clears the ANI threshold.
    // Coverage is deprecated — the indel-aware ANI already folds length disparity into
    // the score, so no separate coverage check or both-directions bookkeeping is needed.
    std::string line;
    std::getline(file, line);  // Skip header

    while (std::getline(file, line)) {
        std::istringstream iss(line);
        std::string query_id, ref_id, ani_str;

        std::getline(iss, query_id, ',');
        std::getline(iss, ref_id, ',');
        std::getline(iss, ani_str, ',');
        double ani = ani_str.empty() ? 0.0 : std::stod(ani_str);

        if (ani >= ani_threshold_) {
            auto qi = id_to_idx.find(query_id);
            auto ri = id_to_idx.find(ref_id);
            if (qi != id_to_idx.end() && ri != id_to_idx.end()) {
                cc.add_edge(static_cast<int>(qi->second), static_cast<int>(ri->second));
            }
        }
    }

    // Extract components via DFS and assign labels
    auto components = cc.get_components();

    std::unordered_map<std::string, int> labels;
    for (size_t cluster_id = 0; cluster_id < components.size(); ++cluster_id) {
        for (int idx : components[cluster_id]) {
            labels[seq_ids[idx]] = static_cast<int>(cluster_id);
        }
    }

    return labels;
}

// ============================================================================
// SimilarityClusterer Implementation
// ============================================================================

SimilarityClusterer::SimilarityClusterer(const Config& config) : config_(config) {}

// Forward declaration: the native CPM implementation is defined below, beside the end-anchor
// split that also uses it.
static std::vector<int> leiden_cpm(int n, const std::vector<std::pair<int,int>>& edges,
                                   const std::vector<double>& weights, double resolution);

// Leiden-CPM clustering over the sparse metrics CSV. CPM is resolution-limit-free, so it keeps
// small densely-connected cliques that single-linkage would chain together through a shared
// conserved core.
//
// This calls the in-process igraph/libleidenalg implementation directly. It previously shelled
// out to workflow/scripts/leiden_cluster.py, costing a full Python interpreter startup PER BIN:
// ~0.38 s against ~0.01 s of actual work on a small bin. That was invisible while bins were few
// and large, but the endpoint filter runs one bin per cluster -- tens of thousands per sample --
// where the interpreter startup was over 97% of the stage's runtime.
static std::unordered_map<std::string, int> cluster_via_leiden(
    const std::string& csv_path,
    const std::vector<std::string>& seq_ids,
    const std::string& intermediate_dir,
    double floor,
    double resolution
) {
    (void)intermediate_dir;   // no scratch files needed now that nothing is handed to a subprocess

    std::unordered_map<std::string, size_t> id_to_idx;
    id_to_idx.reserve(seq_ids.size());
    for (size_t i = 0; i < seq_ids.size(); ++i) id_to_idx[seq_ids[i]] = i;

    // Edges from the sparse metrics (skip header); weight = score, keeping only score >= floor.
    //
    // The CSV carries BOTH directions of every pair, so one edge per row would hand igraph two
    // parallel edges per pair -- a multigraph, not the simple graph CPM is meant to partition.
    // That is not merely cosmetic: on a 13,768-node anchor bin at resolution 0.05 the doubled
    // graph sent Optimiser::move_nodes into a non-terminating improvement cycle (52 h and still
    // moving nodes, confirmed by backtrace); the same bin with one edge per pair partitions in
    // 183 ms. Keep the first direction seen and drop the mirror.
    std::vector<std::pair<int,int>> edges;
    std::vector<double> weights;
    std::unordered_set<uint64_t> seen_pairs;
    std::ifstream in(csv_path);
    std::string line;
    if (std::getline(in, line)) {                       // header
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            size_t c1 = line.find(',');
            if (c1 == std::string::npos) continue;
            size_t c2 = line.find(',', c1 + 1);
            if (c2 == std::string::npos) continue;
            double score;
            try { score = std::stod(line.substr(c2 + 1)); } catch (...) { continue; }
            if (score < floor) continue;
            auto qi = id_to_idx.find(line.substr(0, c1));
            auto ri = id_to_idx.find(line.substr(c1 + 1, c2 - c1 - 1));
            if (qi == id_to_idx.end() || ri == id_to_idx.end()) continue;
            if (qi->second == ri->second) continue;
            uint64_t lo = std::min(qi->second, ri->second);
            uint64_t hi = std::max(qi->second, ri->second);
            if (!seen_pairs.insert((lo << 32) | hi).second) continue;   // mirror row
            edges.emplace_back(static_cast<int>(qi->second), static_cast<int>(ri->second));
            weights.push_back(score);
        }
    }

    auto comm = leiden_cpm(static_cast<int>(seq_ids.size()), edges, weights, resolution);
    std::unordered_map<std::string, int> labels;
    labels.reserve(seq_ids.size());
    for (size_t i = 0; i < seq_ids.size(); ++i) labels[seq_ids[i]] = comm[i];
    return labels;
}

// Leiden-CPM on a small weighted graph via libleidenalg -- the exact C++ library that Python
// leidenalg wraps (Graph + CPMVertexPartition + Optimiser), so results match find_partition.
static std::vector<int> leiden_cpm(int n, const std::vector<std::pair<int,int>>& edges,
                                   const std::vector<double>& weights, double resolution) {
    std::vector<int> out(n, 0);
    if (n <= 1) return out;
    if (edges.empty()) { for (int i = 0; i < n; ++i) out[i] = i; return out; }

    igraph_vector_int_t ev; igraph_vector_int_init(&ev, static_cast<igraph_integer_t>(edges.size()) * 2);
    for (size_t i = 0; i < edges.size(); ++i) {
        VECTOR(ev)[2 * i] = edges[i].first; VECTOR(ev)[2 * i + 1] = edges[i].second;
    }
    igraph_t g; igraph_create(&g, &ev, static_cast<igraph_integer_t>(n), IGRAPH_UNDIRECTED);

    std::vector<double> edge_w(weights);
    std::vector<double> node_sizes(n, 1.0);      // CPM null model = node counts
    Graph* graph = new Graph(&g, edge_w, node_sizes, /*correct_self_loops=*/0);
    CPMVertexPartition* part = new CPMVertexPartition(graph, resolution);
    Optimiser o; o.set_rng_seed(0);
    // leidenalg.find_partition default = 2 iterations (each a full Leiden pass).
    for (int it = 0; it < 2; ++it) { if (o.optimise_partition(part) <= 0.0) break; }
    for (int i = 0; i < n; ++i) out[i] = static_cast<int>(part->membership(i));

    delete part; delete graph;                   // Graph references &g (does not own it)
    igraph_destroy(&g); igraph_vector_int_destroy(&ev);
    return out;
}

void SimilarityClusterer::run_single_bin() {
    std::cout << "========================================\n";
    std::cout << "Similarity Clustering (Single-Bin Mode)\n";
    std::cout << "  Bin ID: " << config_.bin_id << "\n";
    std::cout << "  FASTQ:  " << config_.bin_fastq << "\n";
    std::cout << "  Edges:  edlib ANI >= "
              << (config_.no_sketch_prefilter ? config_.ani_threshold : 1.0 - config_.edit_frac)
              << "\n";
    {
        const bool leiden = config_.partition.empty() ? config_.no_sketch_prefilter
                                                      : config_.partition == "leiden";
        std::cout << "  Partition: " << (leiden ? "leiden-cpm" : "connected-components")
                  << (config_.partition.empty() ? "" : " (ablation override)") << "\n";
    }
    std::cout << "========================================\n";

    // Load the single bin FASTQ
    FastqParser parser(config_.bin_fastq);
    std::vector<std::string> seq_ids;
    std::unordered_map<std::string, std::string> sequences;
    Read read;
    while (parser.next(read)) {
        seq_ids.push_back(read.id);
        sequences[read.id] = read.sequence;
    }

    std::cout << "Loaded " << seq_ids.size() << " reads from bin\n";

    if (seq_ids.size() < 2) {
        std::cout << "Fewer than 2 reads. Creating singleton cluster.\n";
        std::cout << "DEBUG: Singleton cluster (run_single_bin) - count=" << seq_ids.size() << "\n";
        std::unordered_map<std::string, std::vector<std::string>> clusters;
        clusters["-1"] = seq_ids;
        save_clusters(clusters, config_.clusters_json);
        std::cout << "DEBUG: Singleton clusters saved\n";
        return;
    }

    // Create intermediate directory and write FASTA for dashing2
    fs::create_directories(config_.intermediate_dir);
    std::string temp_fasta = config_.intermediate_dir + "/sequences.fasta";
    {
        std::ofstream out(temp_fasta);
        for (const auto& [id, seq] : sequences) {
            out << ">" << id << "\n" << seq << "\n";
        }
    }

    // No-prefilter path: compare every pair in the bin directly, no dashing2 at all.
    //
    // The sketch prefilter only pays for itself when it rejects candidates. The endpoint filter
    // is the case where it cannot -- its threshold must be 0 to avoid discarding true pairs --
    // so dashing2 would accept everything while still costing one subprocess and a dense
    // O(n^2) matrix write per bin. With one bin per cluster (median 7 reads) that fixed cost
    // was the entire stage: 0.37 s per bin against ~21 alignments of real work.
    if (config_.no_sketch_prefilter) {
        fs::remove(temp_fasta);
        std::string csv_path = config_.intermediate_dir + "/metrics_sparse.csv";
        {
            std::ofstream csv(csv_path);
            csv << "query_id,ref_id,ani\n";
            const double floor = config_.ani_threshold;
            // Give edlib exactly the floor's edit budget: at floor 0.5 on a 60bp anchor record
            // that is 30 edits, not the 18 a flat 0.30 cap would allow.
            EdlibAligner aligner(1.0 - floor);
            size_t kept = 0;
            // Row at a time so memory stays O(n) rather than O(n^2); only pairs that clear the
            // edge floor are written, since anything below it can never become an edge.
            for (size_t i = 0; i < seq_ids.size(); ++i) {
                size_t n_rest = seq_ids.size() - i - 1;
                if (n_rest == 0) break;
                std::vector<double> row(n_rest, 0.0);
                const std::string& qs = sequences.at(seq_ids[i]);
                #pragma omp parallel for schedule(static) num_threads(config_.threads)
                for (size_t t = 0; t < n_rest; ++t) {
                    const std::string& rs = sequences.at(seq_ids[i + 1 + t]);
                    auto res = aligner.align_pair(seq_ids[i], seq_ids[i + 1 + t], qs, rs);
                    row[t] = res.empty() ? 0.0 : res[0].ani;
                }
                for (size_t t = 0; t < n_rest; ++t) {
                    if (row[t] < floor) continue;
                    csv << seq_ids[i] << "," << seq_ids[i + 1 + t] << "," << row[t] << "\n";
                    csv << seq_ids[i + 1 + t] << "," << seq_ids[i] << "," << row[t] << "\n";
                    ++kept;
                }
            }
            std::cout << "All-pairs (no sketch prefilter): " << seq_ids.size() << " records, "
                      << kept << " edges >= " << floor << "\n";
        }
        // This path is the endpoint filter, which always partitions with Leiden-CPM: CPM is
        // resolution-limit-free, whereas single-linkage chains A~B~C across a whole bin and a
        // community that large intersects each cluster whole, i.e. no split at all.
        //
        // The ablation override (partition == "cc") swaps in single-linkage connected
        // components over the same edges; the CSV holds only pairs at or above the floor.
        std::unordered_map<std::string, int> labels =
            (config_.partition == "cc")
                ? ConnectedComponentsClusterer(config_.ani_threshold).cluster(csv_path, seq_ids)
                : cluster_via_leiden(csv_path, seq_ids, config_.intermediate_dir,
                                     config_.ani_threshold, config_.leiden_resolution);
        if (config_.cleanup_intermediates) {
            fs::remove(csv_path);
            std::error_code ec; fs::remove(config_.intermediate_dir, ec);
        }
        std::unordered_map<std::string, std::vector<std::string>> local;
        for (const auto& [rid, lab] : labels) local[std::to_string(lab)].push_back(rid);
        std::unordered_map<std::string, std::vector<std::string>> clusters;
        std::vector<std::string> singles;
        int next = 0;
        for (auto& [lab, mem] : local) {
            (void)lab;
            if (mem.size() < 2) singles.insert(singles.end(), mem.begin(), mem.end());
            else clusters[std::to_string(next++)] = std::move(mem);
        }
        if (!singles.empty()) clusters["-1"] = std::move(singles);
        save_clusters(clusters, config_.clusters_json);
        return;
    }

    // Run dashing2 (FullSetSketch, exhaustive pairwise)
    std::string pairwise_path = config_.intermediate_dir + "/pairwise.tsv";
    SourmashRunner sourmash(config_.kmer_size, config_.target_kmers, config_.jaccard_threshold);
    // A dashing2 failure used to turn the whole bin into singletons with only a warning, which
    // silently under-merges (seen 2026-12-14: SIGBUS on one node, 54,223 reads left unmerged).
    // It is now retried, and a persistent failure is an error that fails the job. The seed is
    // fixed, so a run that succeeds on a retry gives the same output as one that succeeds at once.
    constexpr int kDashing2Attempts = 3;
    for (int attempt = 1; ; ++attempt) {
        int status = sourmash.run_dashing2(temp_fasta, pairwise_path, config_.threads);
        if (status == 0) break;
        std::cerr << "dashing2 " << describe_status(status) << " on bin " << config_.bin_id
                  << " (attempt " << attempt << " of " << kDashing2Attempts
                  << "; its stderr is in " << pairwise_path << ".err)\n";
        if (attempt == kDashing2Attempts) {
            throw std::runtime_error("dashing2 failed " + std::to_string(kDashing2Attempts) +
                                     " times on bin " + config_.bin_id + "; see " + pairwise_path + ".err");
        }
        std::error_code ec;
        fs::remove(pairwise_path, ec);
        std::this_thread::sleep_for(std::chrono::seconds(10 * attempt));
    }
    {
        std::error_code ec;
        fs::remove(pairwise_path + ".err", ec);   // success: nothing to diagnose
    }

    // Clean up FASTA (sequences are in memory)
    fs::remove(temp_fasta);

    // Build ID to index map
    std::unordered_map<std::string, size_t> id_to_idx;
    for (size_t i = 0; i < seq_ids.size(); ++i) {
        id_to_idx[seq_ids[i]] = i;
    }

    // =========================================================================
    // STREAMING: Parse dashing2 output row by row and write the passing edges
    // straight to disk. This avoids storing all 14M+ pairs in memory (which was
    // causing OOM on large bins).
    //
    // dashing2's Jaccard selects CANDIDATES; edlib then re-scores every candidate it kept and
    // indel-aware ANI is the edge score, gated by --edit-frac. Jaccard is never an edge score
    // in its own right -- this is the August-11 behaviour, now unconditional.
    // =========================================================================
    std::string csv_path = config_.intermediate_dir + "/metrics_sparse.csv";
    {
        std::ofstream csv(csv_path);
        csv << "query_id,ref_id,ani\n";

        // seq_edit_frac IS the gate on this path: a pair diverging by more than this fraction of
        // the longer read makes edlib return -1, which maps to ANI 0 and drops the edge. The
        // edge floor below is derived from the same number as (1 - edit_frac), so the ceiling
        // and the floor cannot drift apart. Note this is the opposite convention to the endpoint
        // path, which is given an identity floor and derives its edit budget from it.
        EdlibAligner aligner(config_.edit_frac, config_.both_orientations);

        // Parse the dense upper-triangular dashing2 output
        std::ifstream dfile(pairwise_path);
        if (!dfile.is_open()) {
            throw std::runtime_error("cannot open dashing2 output " + pairwise_path + " for bin " + config_.bin_id);
        }

        // Parse header to get column names
        std::vector<std::string> col_names;
        std::string line;
        while (std::getline(dfile, line)) {
            if (line.empty()) continue;
            if (line.substr(0, 8) == "#Sources") {
                std::istringstream iss(line);
                std::string token;
                std::getline(iss, token, '\t');  // Skip "#Sources"
                while (std::getline(iss, token, '\t')) {
                    if (!token.empty()) col_names.push_back(token);
                }
                break;
            }
        }

        // Process rows in chunks: collect passing pairs from one row,
        // run edlib in parallel, write results, then move to next row.
        const double jthresh = config_.jaccard_threshold;
        size_t total_edlib_pairs = 0;
        size_t rows_processed = 0;

        auto phase_start = std::chrono::high_resolution_clock::now();

        while (std::getline(dfile, line)) {
            if (line.empty() || line[0] == '#') continue;

            std::istringstream iss(line);
            std::string row_name;
            std::getline(iss, row_name, '\t');
            // Dashing2 right-pads row labels with spaces to fixed column width.
            while (!row_name.empty() && std::isspace(static_cast<unsigned char>(row_name.back()))) {
                row_name.pop_back();
            }

            auto ri = id_to_idx.find(row_name);
            if (ri == id_to_idx.end()) continue;

            // Collect passing neighbors for this row
            struct Neighbor {
                std::string name;
                size_t idx;
                double sim;   // dashing2 Jaccard; selects candidates only, never an edge score
            };
            std::vector<Neighbor> neighbors;

            std::string cell;
            size_t col = 0;
            while (std::getline(iss, cell, '\t')) {
                if (cell != "-" && !cell.empty() && col < col_names.size()) {
                    try {
                        double sim = std::stod(cell);
                        if (sim >= jthresh) {
                            auto ci = id_to_idx.find(col_names[col]);
                            if (ci != id_to_idx.end() && ci->second != ri->second) {
                                neighbors.push_back({col_names[col], ci->second, sim});
                            }
                        }
                    } catch (...) {}
                }
                ++col;
            }

            if (neighbors.empty()) {
                ++rows_processed;
                continue;
            }

            size_t n_neighbors = neighbors.size();

            // Re-score this row's dashing2 candidates with indel-aware ANI. align_pair returns
            // BOTH directions, so we write one line per result rather than mirroring by hand.
            std::vector<std::vector<EdlibAligner::Result>> batch_results(n_neighbors);

            #pragma omp parallel for schedule(dynamic) num_threads(config_.threads)
            for (size_t k = 0; k < n_neighbors; ++k) {
                const std::string& query_seq = sequences.at(row_name);
                const std::string& ref_seq = sequences.at(neighbors[k].name);
                batch_results[k] = aligner.align_pair(
                    row_name, neighbors[k].name, query_seq, ref_seq);
            }

            for (size_t k = 0; k < n_neighbors; ++k) {
                for (const auto& r : batch_results[k]) {
                    csv << r.query_id << "," << r.ref_id << "," << r.ani << "\n";
                }
            }

            total_edlib_pairs += n_neighbors;
            ++rows_processed;

            if (rows_processed % 500 == 0) {
                std::cout << "  Processed " << rows_processed << "/" << seq_ids.size()
                          << " rows, " << total_edlib_pairs << " edlib pairs\n";
            }
        }

        auto phase_end = std::chrono::high_resolution_clock::now();
        auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(phase_end - phase_start).count();
        std::cout << "Streaming complete: " << total_edlib_pairs
                  << " pairs from " << rows_processed << " rows [" << elapsed << "s]\n";

        // dashing2 writes one header column and one row per sequence. Fewer means a truncated or
        // otherwise incomplete matrix, whose missing pairs would silently be missing edges.
        if (col_names.size() != seq_ids.size() || rows_processed != seq_ids.size()) {
            throw std::runtime_error("incomplete dashing2 output for bin " + config_.bin_id + ": " +
                                     std::to_string(col_names.size()) + " columns and " +
                                     std::to_string(rows_processed) + " rows for " +
                                     std::to_string(seq_ids.size()) + " reads");
        }
    }

    // Clean up dashing2 output
    if (config_.cleanup_intermediates) {
        fs::remove(pairwise_path);
    }

    // Cluster from the metrics CSV on disk with single-linkage connected components.
    // Column 3 is edlib ANI, so the floor is the identity implied by the same edit budget the
    // aligner was given -- one number governing both, rather than a second threshold that can
    // silently contradict the ceiling.
    //
    // The ablation override (partition == "leiden") partitions the same edges, at the same floor,
    // with Leiden-CPM instead; cluster_via_leiden drops rows below the floor and the mirrored
    // direction of each pair, so it sees exactly the graph single-linkage would.
    const double edge_floor = 1.0 - config_.edit_frac;
    std::unordered_map<std::string, int> labels =
        (config_.partition == "leiden")
            ? cluster_via_leiden(csv_path, seq_ids, config_.intermediate_dir,
                                 edge_floor, config_.leiden_resolution)
            : ConnectedComponentsClusterer(edge_floor).cluster(csv_path, seq_ids);

    // Clean up metrics CSV
    if (config_.cleanup_intermediates) {
        fs::remove(csv_path);
        std::error_code ec;
        fs::remove(config_.intermediate_dir, ec);
    }

    // Group by cluster label
    std::unordered_map<std::string, std::vector<std::string>> clusters;
    std::unordered_map<int, std::vector<std::string>> local_clusters;
    for (const auto& [read_id, label] : labels) {
        local_clusters[label].push_back(read_id);
    }
    int next_id = 0;
    std::vector<std::string> singletons;
    for (auto& [label, members] : local_clusters) {
        if (members.size() >= 2) {
            clusters[std::to_string(next_id++)] = std::move(members);
        } else {
            singletons.insert(singletons.end(), members.begin(), members.end());
        }
    }
    if (!singletons.empty()) {
        clusters["-1"] = std::move(singletons);
    }

    // Write output
    std::cout << "Writing clusters JSON to " << config_.clusters_json << "...\n";
    save_clusters(clusters, config_.clusters_json);

    std::cout << "========================================\n";
    std::cout << "Single-bin clustering complete!\n";
    std::cout << "========================================\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " --single-bin [options]\n"
              << "\n"
              << "Clusters one bin. Two modes, selected by --no-sketch-prefilter:\n"
              << "  default    dashing2 sketch prefilter (Jaccard candidates), streamed row by row\n"
              << "             -> edlib indel-aware ANI edges -> single-linkage connected components\n"
              << "  all-pairs  every pair in the bin, streamed row by row -> edlib indel-aware\n"
              << "             ANI edges -> Leiden-CPM\n"
              << "\n"
              << "Options:\n"
              << "  --single-bin            Required; the only supported mode\n"
              << "  --bin-fastq FILE        Path to the bin FASTQ\n"
              << "  --bin-id STRING         Bin identifier\n"
              << "  --clusters-json FILE    Output clusters JSON\n"
              << "  --intermediate-dir DIR  Intermediate files directory\n"
              << "  --jaccard-threshold F   Jaccard floor for dashing2 CANDIDATE selection;\n"
              << "                          edlib then re-scores what it keeps (default: 0.17)\n"
              << "  --edit-frac F           Max edit distance for the dashing2 path's edlib\n"
              << "                          re-score, as a fraction of the longer read. Also\n"
              << "                          sets that path's edge floor to 1-F (default: 0.30)\n"
              << "  --ani-threshold F       Indel-aware ANI edge floor for the all-pairs\n"
              << "                          (--no-sketch-prefilter) path (default: 0.91)\n"
              << "  --no-sketch-prefilter   Skip dashing2 entirely; compare every pair in the bin.\n"
              << "                          Use when the prefilter threshold is 0 (it then rejects\n"
              << "                          nothing and only costs a subprocess per bin).\n"
              << "  --leiden-resolution F   CPM resolution wherever Leiden-CPM is used (default: 0.86)\n"
              << "  --partition cc|leiden   ABLATION ONLY: force this partitioner on whichever path\n"
              << "  --both-orientations     ABLATION ONLY: compare reads in both orientations (dashing2 path)\n"
              << "                          runs. Omit it for the pipeline's behaviour (connected\n"
              << "                          components with the prefilter, Leiden-CPM without)\n"
              << "  --kmer-sizes INT        K-mer size (default: 21)\n"
              << "  --target-kmers INT      Target k-mers per sketch (default: 100)\n"
              << "  --threads INT           Number of threads\n"
              << "  --cleanup-intermediates Delete intermediate files after clustering\n"
              << "  -h, --help              Show this help\n";
}

int main(int argc, char* argv[]) {
    dedup::SimilarityClusterer::Config config;

    static struct option long_options[] = {
        {"clusters-json",      required_argument, nullptr, 'c'},
        {"intermediate-dir",   required_argument, nullptr, 'I'},
        {"jaccard-threshold",  required_argument, nullptr, 'j'},
        {"ani-threshold",      required_argument, nullptr, 'a'},
        {"kmer-sizes",         required_argument, nullptr, 'k'},
        {"target-kmers",       required_argument, nullptr, 'K'},
        {"threads",            required_argument, nullptr, 't'},
        {"edit-frac",          required_argument, nullptr, 'e'},
        {"no-sketch-prefilter", no_argument,      nullptr, 'N'},
        {"cleanup-intermediates", no_argument,    nullptr, 'X'},
        {"single-bin",         no_argument,       nullptr, '1'},
        {"bin-fastq",          required_argument, nullptr, 'F'},
        {"bin-id",             required_argument, nullptr, 'D'},
        {"leiden-resolution",  required_argument, nullptr, 'R'},
        {"partition",          required_argument, nullptr, 'P'},
        {"both-orientations",  no_argument,       nullptr, 'O'},
        {"help",               no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "c:I:j:a:e:R:k:K:t:h",
                              long_options, nullptr)) != -1) {
        switch (opt) {
            case 'c': config.clusters_json = optarg; break;
            case 'I': config.intermediate_dir = optarg; break;
            case 'j': config.jaccard_threshold = std::stod(optarg); break;
            case 'a': config.ani_threshold = std::stod(optarg); break;
            case 'k': config.kmer_size = std::stoi(optarg); break;
            case 'K': config.target_kmers = std::stoi(optarg); break;
            case 't': config.threads = std::stoi(optarg); break;
            case 'e': config.edit_frac = std::stod(optarg); break;
            case 'N': config.no_sketch_prefilter = true; break;
            case 'X': config.cleanup_intermediates = true; break;
            case '1': config.single_bin_mode = true; break;
            case 'F': config.bin_fastq = optarg; break;
            case 'D': config.bin_id = optarg; break;
            case 'R': config.leiden_resolution = std::stod(optarg); break;
            case 'P': config.partition = optarg; break;
            case 'O': config.both_orientations = true; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (!config.single_bin_mode) {
        std::cerr << "Error: --single-bin is required (it is the only supported mode)\n";
        print_usage(argv[0]);
        return 1;
    }
    if (!config.partition.empty() && config.partition != "cc" && config.partition != "leiden") {
        std::cerr << "Error: --partition must be 'cc' or 'leiden', not '" << config.partition << "'\n";
        return 1;
    }
    if (config.bin_fastq.empty() || config.bin_id.empty() ||
        config.clusters_json.empty() || config.intermediate_dir.empty()) {
        std::cerr << "Error: --single-bin requires --bin-fastq, --bin-id, "
                  << "--clusters-json, --intermediate-dir\n";
        print_usage(argv[0]);
        return 1;
    }
    // Default team size for any parallel region that does not carry its own num_threads clause.
    //
    // This is NOT what limits this process's thread count, and cannot be. The threads come from
    // OpenBLAS (reached via igraph -> libblas), which builds its pool in the library
    // INITIALISER -- before main() is entered, so this call runs far too late to affect it. The
    // callers cap it instead, by exporting OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1 before
    // launching this binary (parallel_bin_cluster.sh, merge_loop.sh). See
    // openblas_thread_investigation.txt for the measurements.
    //
    // What this call does buy: a future parallel region added without an explicit num_threads
    // clause runs at the per-job width rather than inheriting the environment's 1. The one
    // region that exists today pins itself, so this is purely defensive.
    omp_set_num_threads(config.threads > 0 ? config.threads : 1);

    try {
        dedup::SimilarityClusterer clusterer(config);
        clusterer.run_single_bin();
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
