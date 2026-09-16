#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include <edlib.h>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <numeric>
#include <random>
#include <vector>
#include <getopt.h>

namespace dedup {

double mean_phred_quality(const std::string& quality) {
    if (quality.empty()) return 0.0;
    double sum = 0.0;
    for (char c : quality) {
        sum += static_cast<double>(c) - 33.0;
    }
    return sum / static_cast<double>(quality.size());
}

// Indel-aware ANI, identical to the rule EdlibAligner uses in similarity_cluster.cpp:
// 1 - editDistance / max(len), with edlib given an edit budget of edit_frac * max(len) so it
// can early-exit on clearly-unrelated pairs. A pair that blows the budget returns -1, which
// maps to ANI 0 -- the same treatment the clusterer gives it.
static double pair_ani(const std::string& a, const std::string& b, double edit_frac) {
    const size_t max_len = std::max(a.size(), b.size());
    if (max_len == 0) return 0.0;

    int max_k = static_cast<int>(edit_frac * static_cast<double>(max_len));
    if (max_k < 1) max_k = 1;

    EdlibAlignResult r = edlibAlign(
        a.c_str(), static_cast<int>(a.size()),
        b.c_str(), static_cast<int>(b.size()),
        edlibNewAlignConfig(max_k, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0)
    );

    double ani = 0.0;
    if (r.status == EDLIB_STATUS_OK && r.editDistance != -1) {
        ani = std::max(0.0, 1.0 - static_cast<double>(r.editDistance) /
                                  static_cast<double>(max_len));
    }
    edlibFreeAlignResult(r);
    return ani;
}

// Per-cluster diagnostic emitted alongside the reps. within_density is the fraction of scored
// candidate-reference pairs clearing the edge floor (1 - edit_frac). A genuine duplicate family
// is a near-complete graph and sits near 1.0; a cluster assembled by single-linkage chaining
// sits near 0, because its members are only transitively related. The two populations are
// orders of magnitude apart, so this is a usable purity signal, not a marginal one.
struct ClusterStat {
    std::string cluster_id;
    size_t size = 0;
    size_t candidates = 0;
    size_t refs = 0;
    size_t pairs_scored = 0;
    std::string medoid;
    double medoid_mean_ani = 0.0;
    double within_density = 0.0;
};

void select_representatives(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& out_clusters_path,
    const std::string& out_reps_path,
    const std::string& out_density_path,
    size_t k_reps,
    size_t n_candidates,
    size_t n_refs,
    double edit_frac
) {
    auto clusters = load_clusters(clusters_path);
    std::cout << "Loaded " << clusters.size() << " clusters\n";

    FastqParser parser(reads_path);
    auto reads_map = parser.load_map();
    std::cout << "Loaded " << reads_map.size() << " reads\n";

    const double edge_floor = 1.0 - edit_frac;

    // Quality-descending comparator: the previous selection rule, still used to order the
    // non-candidate tail and to break ties between equally central candidates.
    auto by_quality = [&reads_map](const std::string& a, const std::string& b) {
        auto it_a = reads_map.find(a);
        auto it_b = reads_map.find(b);
        if (it_a == reads_map.end()) return false;
        if (it_b == reads_map.end()) return true;
        double qa = mean_phred_quality(it_a->second.quality);
        double qb = mean_phred_quality(it_b->second.quality);
        if (qa != qb) return qa > qb;
        if (it_a->second.length() != it_b->second.length())
            return it_a->second.length() > it_b->second.length();
        return a < b;
    };

    // Work list: every cluster that needs medoid scoring. Singletons and pairs cannot have a
    // meaningful medoid, so they keep the quality ordering and never reach edlib.
    std::vector<std::string> work_ids;
    for (const auto& [cluster_id, read_ids] : clusters) {
        if (cluster_id != "-1" && read_ids.size() >= 3) work_ids.push_back(cluster_id);
    }
    std::sort(work_ids.begin(), work_ids.end());   // deterministic iteration order

    std::vector<std::vector<std::string>> ordered(work_ids.size());
    std::vector<ClusterStat> stats(work_ids.size());

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < work_ids.size(); ++w) {
        const std::string& cluster_id = work_ids[w];
        std::vector<std::string> members = clusters.at(cluster_id);
        const size_t n = members.size();

        // Deterministic per-cluster shuffle: seeding from the cluster id makes the sample
        // independent of thread scheduling, so a rerun reproduces the same representatives.
        std::vector<std::string> shuffled = members;
        std::mt19937_64 rng(std::hash<std::string>{}(cluster_id));
        std::shuffle(shuffled.begin(), shuffled.end(), rng);

        const size_t k = std::min(n_candidates, n);
        const size_t m = std::min(n_refs, n);

        std::vector<std::string> cands(shuffled.begin(), shuffled.begin() + k);
        std::vector<std::string> refs(shuffled.begin(), shuffled.begin() + m);

        std::vector<double> mean_ani(k, 0.0);
        size_t pairs_scored = 0;
        size_t pairs_over_floor = 0;

        for (size_t i = 0; i < k; ++i) {
            auto it_c = reads_map.find(cands[i]);
            if (it_c == reads_map.end()) continue;
            const std::string& cseq = it_c->second.sequence;

            double sum = 0.0;
            size_t cnt = 0;
            for (const auto& rid : refs) {
                if (rid == cands[i]) continue;          // skip self-pair
                auto it_r = reads_map.find(rid);
                if (it_r == reads_map.end()) continue;
                double ani = pair_ani(cseq, it_r->second.sequence, edit_frac);
                sum += ani;
                ++cnt;
                if (ani >= edge_floor) ++pairs_over_floor;
            }
            if (cnt) mean_ani[i] = sum / static_cast<double>(cnt);
            pairs_scored += cnt;
        }

        // Most central candidate first; quality breaks ties between equally central reads.
        std::vector<size_t> order(k);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            if (mean_ani[x] != mean_ani[y]) return mean_ani[x] > mean_ani[y];
            return by_quality(cands[x], cands[y]);
        });

        std::vector<std::string> result;
        result.reserve(n);
        std::vector<bool> taken(k, false);
        for (size_t idx : order) {
            result.push_back(cands[idx]);
            taken[idx] = true;
        }

        // Everything not sampled as a candidate keeps the old quality ordering behind the
        // medoid-ranked head, so k_reps larger than the candidate pool still degrades sanely.
        std::vector<std::string> cand_set(cands.begin(), cands.end());
        std::sort(cand_set.begin(), cand_set.end());
        std::vector<std::string> tail;
        tail.reserve(n > k ? n - k : 0);
        for (const auto& rid : members) {
            if (!std::binary_search(cand_set.begin(), cand_set.end(), rid)) tail.push_back(rid);
        }
        std::sort(tail.begin(), tail.end(), by_quality);
        result.insert(result.end(), tail.begin(), tail.end());

        ClusterStat st;
        st.cluster_id      = cluster_id;
        st.size            = n;
        st.candidates      = k;
        st.refs            = m;
        st.pairs_scored    = pairs_scored;
        st.medoid          = result.empty() ? std::string() : result.front();
        st.medoid_mean_ani = order.empty() ? 0.0 : mean_ani[order.front()];
        st.within_density  = pairs_scored
                             ? static_cast<double>(pairs_over_floor) /
                               static_cast<double>(pairs_scored)
                             : 0.0;

        ordered[w] = std::move(result);
        stats[w]   = std::move(st);
    }

    // Assemble outputs: medoid-ordered clusters above, quality-ordered small ones below.
    std::unordered_map<std::string, std::vector<std::string>> ordered_clusters;
    std::vector<std::string> rep_ids;

    for (size_t w = 0; w < work_ids.size(); ++w) {
        const auto& ids = ordered[w];
        ordered_clusters[work_ids[w]] = ids;
        size_t k = std::min(k_reps, ids.size());
        for (size_t i = 0; i < k; ++i) rep_ids.push_back(ids[i]);
    }

    for (auto& [cluster_id, read_ids] : clusters) {
        if (ordered_clusters.count(cluster_id)) continue;   // already medoid-ordered

        if (cluster_id == "-1") {
            ordered_clusters[cluster_id] = read_ids;
            for (const auto& rid : read_ids) rep_ids.push_back(rid);
            continue;
        }
        std::sort(read_ids.begin(), read_ids.end(), by_quality);
        ordered_clusters[cluster_id] = read_ids;
        size_t k = std::min(k_reps, read_ids.size());
        for (size_t i = 0; i < k; ++i) rep_ids.push_back(read_ids[i]);
    }

    save_clusters(ordered_clusters, out_clusters_path);
    std::cout << "Wrote ordered clusters to " << out_clusters_path << "\n";

    std::sort(rep_ids.begin(), rep_ids.end());

    FastqWriter writer(out_reps_path, false);
    size_t reps_written = 0;
    for (const auto& rid : rep_ids) {
        auto it = reads_map.find(rid);
        if (it != reads_map.end()) {
            writer.write(it->second);
            ++reps_written;
        }
    }
    writer.flush();
    std::cout << "Wrote " << reps_written << " representatives to " << out_reps_path << "\n";

    std::cout << "Medoid-scored " << work_ids.size() << " clusters (>=3 reads) with "
              << n_candidates << " candidates x " << n_refs << " refs\n";

    if (!out_density_path.empty()) {
        std::ofstream out(out_density_path);
        if (!out) throw std::runtime_error("cannot write " + out_density_path);
        out << "cluster_id\tsize\tcandidates\trefs\tpairs_scored\tmedoid\t"
               "medoid_mean_ani\twithin_density\n";
        for (const auto& st : stats) {
            out << st.cluster_id << '\t' << st.size << '\t' << st.candidates << '\t'
                << st.refs << '\t' << st.pairs_scored << '\t' << st.medoid << '\t'
                << st.medoid_mean_ani << '\t' << st.within_density << '\n';
        }
        std::cout << "Wrote per-cluster density to " << out_density_path << "\n";
    }
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --clusters FILE          Input clusters JSON\n"
              << "  --reads FILE             Input FASTQ (gzipped or plain)\n"
              << "  --out-clusters FILE      Output ordered clusters JSON (medoid at index 0)\n"
              << "  --out-reps FILE          Output representatives-only FASTQ\n"
              << "  --out-density FILE       Optional per-cluster density/medoid TSV\n"
              << "  --k-reps INT             Number of reps per cluster (default: 1)\n"
              << "  --medoid-candidates INT  Candidates scored per cluster (default: 50)\n"
              << "  --medoid-refs INT        References each candidate is scored against"
                                           " (default: 2000)\n"
              << "  --edit-frac FLOAT        edlib edit budget as a fraction of the longer\n"
              << "                           read; also sets the density edge floor at\n"
              << "                           1 - edit_frac (default: 0.30)\n"
              << "  -h, --help               Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string clusters, reads, out_clusters, out_reps, out_density;
    size_t k_reps = 1;
    size_t n_candidates = 50;
    size_t n_refs = 2000;
    double edit_frac = 0.30;

    static struct option long_options[] = {
        {"clusters",          required_argument, nullptr, 'c'},
        {"reads",             required_argument, nullptr, 'r'},
        {"out-clusters",      required_argument, nullptr, 'o'},
        {"out-reps",          required_argument, nullptr, 'R'},
        {"out-density",       required_argument, nullptr, 'D'},
        {"k-reps",            required_argument, nullptr, 'k'},
        {"medoid-candidates", required_argument, nullptr, 'C'},
        {"medoid-refs",       required_argument, nullptr, 'M'},
        {"edit-frac",         required_argument, nullptr, 'e'},
        {"help",              no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "c:r:o:R:D:k:C:M:e:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'c': clusters = optarg; break;
            case 'r': reads = optarg; break;
            case 'o': out_clusters = optarg; break;
            case 'R': out_reps = optarg; break;
            case 'D': out_density = optarg; break;
            case 'k': k_reps = std::stoul(optarg); break;
            case 'C': n_candidates = std::stoul(optarg); break;
            case 'M': n_refs = std::stoul(optarg); break;
            case 'e': edit_frac = std::stod(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (clusters.empty() || reads.empty() || out_clusters.empty() || out_reps.empty()) {
        std::cerr << "Error: --clusters, --reads, --out-clusters and --out-reps are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::select_representatives(clusters, reads, out_clusters, out_reps, out_density,
                                      k_reps, n_candidates, n_refs, edit_frac);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
