#include "common/json_utils.hpp"
#include "common/fastq_parser.hpp"
#include <iostream>
#include <algorithm>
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

void select_representatives(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& out_clusters_path,
    const std::string& out_reps_path,
    size_t k_reps
) {
    // Load clusters: cluster_id -> [read_id, ...]
    auto clusters = load_clusters(clusters_path);
    std::cout << "Loaded " << clusters.size() << " clusters\n";

    // Load reads into map
    FastqParser parser(reads_path);
    auto reads_map = parser.load_map();
    std::cout << "Loaded " << reads_map.size() << " reads\n";

    // Reorder each cluster: best representative at index 0
    std::unordered_map<std::string, std::vector<std::string>> ordered_clusters;
    std::vector<std::string> rep_ids;

    for (auto& [cluster_id, read_ids] : clusters) {
        if (cluster_id == "-1") {
            // Singletons: each is its own representative
            ordered_clusters[cluster_id] = read_ids;
            for (const auto& rid : read_ids) {
                rep_ids.push_back(rid);
            }
            continue;
        }

        if (read_ids.size() <= 1) {
            ordered_clusters[cluster_id] = read_ids;
            if (!read_ids.empty()) {
                rep_ids.push_back(read_ids[0]);
            }
            continue;
        }

        // Sort by (mean_phred desc, length desc)
        std::sort(read_ids.begin(), read_ids.end(),
            [&reads_map](const std::string& a, const std::string& b) {
                auto it_a = reads_map.find(a);
                auto it_b = reads_map.find(b);
                if (it_a == reads_map.end()) return false;
                if (it_b == reads_map.end()) return true;

                double qa = mean_phred_quality(it_a->second.quality);
                double qb = mean_phred_quality(it_b->second.quality);

                if (qa != qb) return qa > qb;
                if (it_a->second.length() != it_b->second.length())
                    return it_a->second.length() > it_b->second.length();
                return a < b;  // deterministic tiebreaker
            }
        );

        ordered_clusters[cluster_id] = read_ids;
        // Push top K representatives (by quality) for merge reconnection
        size_t k = std::min(k_reps, read_ids.size());
        for (size_t i = 0; i < k; ++i) {
            rep_ids.push_back(read_ids[i]);
        }
    }

    // Save ordered clusters
    save_clusters(ordered_clusters, out_clusters_path);
    std::cout << "Wrote ordered clusters to " << out_clusters_path << "\n";

    // Sort rep IDs for deterministic output (unordered_map iteration is non-deterministic)
    std::sort(rep_ids.begin(), rep_ids.end());

    // Write representatives-only FASTQ
    FastqWriter writer(out_reps_path, false);  // plain text (not gzipped)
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
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --clusters FILE      Input clusters JSON\n"
              << "  --reads FILE         Input FASTQ (gzipped or plain)\n"
              << "  --out-clusters FILE  Output ordered clusters JSON (representative at index 0)\n"
              << "  --out-reps FILE      Output representatives-only FASTQ\n"
              << "  --k-reps INT         Number of reps per cluster (default: 1)\n"
              << "  -h, --help           Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string clusters, reads, out_clusters, out_reps;
    size_t k_reps = 1;

    static struct option long_options[] = {
        {"clusters",     required_argument, nullptr, 'c'},
        {"reads",        required_argument, nullptr, 'r'},
        {"out-clusters", required_argument, nullptr, 'o'},
        {"out-reps",     required_argument, nullptr, 'R'},
        {"k-reps",       required_argument, nullptr, 'k'},
        {"help",         no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "c:r:o:R:k:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'c': clusters = optarg; break;
            case 'r': reads = optarg; break;
            case 'o': out_clusters = optarg; break;
            case 'R': out_reps = optarg; break;
            case 'k': k_reps = std::stoul(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (clusters.empty() || reads.empty() || out_clusters.empty() || out_reps.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::select_representatives(clusters, reads, out_clusters, out_reps, k_reps);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
