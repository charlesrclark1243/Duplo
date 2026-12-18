#pragma once

#include "common/types.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <tuple>
#include <mutex>

namespace dedup {

// ============================================================================
// DFS-based Connected Components
// ============================================================================

class DFSConnectedComponents {
public:
    explicit DFSConnectedComponents(size_t n);

    // Add an edge between nodes
    void add_edge(int x, int y);

    // Get all connected components via DFS traversal
    std::vector<std::vector<int>> get_components();

private:
    size_t n_;
    std::vector<std::vector<int>> adj_;  // Adjacency list
    std::vector<bool> visited_;

    // DFS helper
    void dfs(int node, std::vector<int>& component);
};

// ============================================================================
// Sketch Runner (external dashing2 CLI)
// ============================================================================

class SourmashRunner {
public:
    SourmashRunner(int kmer_size, int target_kmers, double jaccard_threshold);

    // Run dashing2: sketch + exhaustive pairwise in a single invocation (FullSetSketch).
    // Returns the std::system status (0 = success); dashing2's stderr goes to <output_path>.err.
    int run_dashing2(const std::string& fasta_path, const std::string& output_path,
                     int threads) const;

private:
    int kmer_size_;
    int target_kmers_;
    double jaccard_threshold_;
};

// ============================================================================
// Edlib Aligner
// ============================================================================

// Indel-aware ANI (1 - editDistance/max(len)) needs only the edit distance, so edlib runs
// in EDLIB_TASK_DISTANCE mode. Coverage is gone: it required the alignment path and CIGAR
// parsing on every pair, and the length-normalized ANI already folds in length disparity.
class EdlibAligner {
public:
    struct Result {
        std::string query_id;
        std::string ref_id;
        double ani;
    };

    // max_edit_frac is edlib's early-exit budget as a fraction of the longer sequence. It must
    // never be tighter than the edge floor's own budget, or pairs the threshold would accept
    // are rejected before it is ever applied -- see align_pair.
    // both_orientations (ABLATION ONLY, --both-orientations): also align the query against the
    // reverse complement of the reference and keep the smaller edit distance, so copies of one
    // molecule read from opposite strands can be joined. Off in the pipeline.
    explicit EdlibAligner(double max_edit_frac = 0.30, bool both_orientations = false)
        : max_edit_frac_(max_edit_frac), both_orientations_(both_orientations) {}

    // Align a pair, returns results for BOTH directions
    std::vector<Result> align_pair(
        const std::string& query_id,
        const std::string& ref_id,
        const std::string& query_seq,
        const std::string& ref_seq
    ) const;

private:
    double max_edit_frac_;
    bool both_orientations_;
};

// ============================================================================
// Connected Components Clustering
// ============================================================================

class ConnectedComponentsClusterer {
public:
    explicit ConnectedComponentsClusterer(double ani_threshold);

    // Cluster from sparse CSV
    // Returns: read_id -> cluster_label
    std::unordered_map<std::string, int> cluster(
        const std::string& sparse_csv_path,
        const std::vector<std::string>& seq_ids
    ) const;

private:
    double ani_threshold_;
};

// ============================================================================
// Main Orchestrator
// ============================================================================

// One bin per process. The two stages of the pipeline take disjoint paths through
// run_single_bin():
//
//   similarity clustering  dashing2 sketch prefilter -> streaming loop -> Jaccard edges
//                          -> single-linkage (ConnectedComponentsClusterer)
//   endpoint filter        no_sketch_prefilter -> all-pairs edlib -> indel-aware ANI edges
//                          -> Leiden-CPM
//
// The partitioner follows from the path. Config::partition overrides it for the ablation
// experiments (experiments/ablations/); left empty, each path keeps its own partitioner.
class SimilarityClusterer {
public:
    struct Config {
        // I/O paths
        std::string clusters_json;
        std::string intermediate_dir;

        // Thresholds
        double jaccard_threshold = 0.17;

        // Edge floor for the all-pairs (endpoint) path, where edlib identity IS the edge score.
        double ani_threshold = 0.91;

        // Maximum accepted EDIT DISTANCE for the dashing2 path's edlib re-score, as a fraction
        // of the longer read -- a divergence budget, not an identity. It is edlib's early-exit
        // budget AND, as (1 - edit_frac), the edge floor, so the two can never disagree. A pair
        // diverging by more than this makes edlib return -1, which maps to ANI 0 and drops the
        // edge.
        //
        // This replaces a separate ani_threshold on that path, which was inert: the flat edit
        // ceiling rejected pairs before any threshold below 1-ceiling was ever consulted, so
        // every value in [0, 0.70] produced identical output.
        double edit_frac = 0.30;

        // Skip the dashing2 sketch prefilter entirely and compare every pair in the bin.
        // The prefilter exists to shrink the candidate set before alignment; it is only worth
        // its cost when it actually rejects pairs. For the endpoint filter it cannot: pairs the
        // split accepts can share no k-mers at all, so no non-zero threshold is safe and the
        // threshold is set to 0 -- at which point
        // dashing2 accepts everything, and its only effect is one subprocess plus a dense
        // matrix write per bin. With bins as small as a single cluster (median 7 reads) that
        // fixed cost dominates the entire stage.
        bool no_sketch_prefilter = false;

        // Sketch params
        int kmer_size = 21;
        int target_kmers = 100;

        // Threading
        int threads = 1;

        // Cleanup options
        bool cleanup_intermediates = false;  // Delete pairwise.csv and metrics_sparse.csv after use

        // Single-bin mode (for per-bin Snakemake jobs)
        bool single_bin_mode = false;
        std::string bin_fastq;   // Path to single bin FASTQ
        std::string bin_id;      // Bin identifier

        // CPM resolution, used wherever Leiden-CPM partitions the graph: always on the
        // no_sketch_prefilter (endpoint filter) path, and on the dashing2 path only when
        // partition == "leiden".
        double leiden_resolution = 0.86;

        // Partitioner override, for the ablation experiments only. "" keeps each path's own
        // partitioner (connected components on the dashing2 path, Leiden-CPM on the
        // no_sketch_prefilter path), which is the pipeline's behaviour. "cc" or "leiden" forces
        // that partitioner on whichever path runs.
        std::string partition;

        // Ablation only (--both-orientations): compare reads in both orientations on the dashing2
        // path. dashing2 already sketches canonical k-mers, so only the edlib step is affected.
        bool both_orientations = false;
    };

    explicit SimilarityClusterer(const Config& config);

    // Run single-bin mode (for per-bin Snakemake jobs)
    void run_single_bin();

private:
    Config config_;
};

}  // namespace dedup
