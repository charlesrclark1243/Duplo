#include "extract_consensus_inputs.hpp"
#include "common/fastq_parser.hpp"
#include "common/json_utils.hpp"
#include <iostream>
#include <getopt.h>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace dedup {

void extract_consensus_inputs(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& fastas_dir,
    const std::string& quals_json_path,
    const std::string& singletons_path
) {
    // Load clusters: cluster_id -> [read_id, ...]
    auto clusters = load_clusters(clusters_path);
    std::cout << "Loaded " << clusters.size() << " clusters\n";

    // Build lookup: read_id -> cluster_id (only for multi-member clusters)
    // Also track which reads belong to multi-member clusters
    std::unordered_map<std::string, std::string> read_to_cluster;
    std::unordered_set<std::string> multi_member_reads;
    size_t multi_cluster_count = 0;

    for (const auto& [cluster_id, read_ids] : clusters) {
        if (cluster_id == "-1") continue;  // singletons handled separately
        if (read_ids.size() < 2) continue;  // size-1 clusters are pass-through

        ++multi_cluster_count;
        for (const auto& rid : read_ids) {
            read_to_cluster[rid] = cluster_id;
            multi_member_reads.insert(rid);
        }
    }

    std::cout << "Multi-member clusters: " << multi_cluster_count << "\n";
    std::cout << "Reads in multi-member clusters: " << multi_member_reads.size() << "\n";

    // Create output directory tree for per-cluster FASTA files.
    std::filesystem::remove_all(fastas_dir);  // Clear if exists
    std::filesystem::create_directories(fastas_dir);

    // Quality data: cluster_id -> {read_id -> quality_string}
    JsonValue quals_json = JsonValue::make_object();

    // Singletons writer
    FastqWriter singletons_writer(singletons_path, true);

    // Stream through reads
    FastqParser parser(reads_path);
    Read read;
    size_t singleton_count = 0;
    size_t consensus_read_count = 0;

    while (parser.next(read)) {
        auto it = read_to_cluster.find(read.id);
        if (it != read_to_cluster.end()) {
            // Multi-member cluster: write FASTA and save quality
            const std::string& cid = it->second;
            // Write using append mode to avoid keeping thousands of files open
            // when many clusters are present in a sample.
            const std::string fasta_path = fastas_dir + "/" + cid + ".fasta";
            std::ofstream fasta_out(fasta_path, std::ios::app);
            if (!fasta_out.is_open()) {
                throw std::runtime_error("Failed to open FASTA file for writing: " + fasta_path);
            }
            fasta_out << ">" << read.id << "\n" << read.sequence << "\n";

            // Save quality string in JSON
            if (!quals_json.has(cid)) {
                quals_json[cid] = JsonValue::make_object();
            }
            quals_json[cid][read.id] = JsonValue(read.quality);

            ++consensus_read_count;
        } else {
            // Singleton or size-1 cluster: pass through
            singletons_writer.write(read);
            ++singleton_count;
        }
    }

    singletons_writer.flush();

    // Save quality JSON
    save_json(quals_json, quals_json_path, 2);

    std::cout << "Wrote " << consensus_read_count << " reads to " << multi_cluster_count << " cluster FASTAs\n";
    std::cout << "Wrote " << singleton_count << " singleton/pass-through reads\n";
    std::cout << "Quality JSON: " << quals_json_path << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --clusters FILE       Clusters JSON file\n"
              << "  --reads FILE          Input FASTQ file (gzipped)\n"
              << "  --fastas-dir DIR      Output directory for per-cluster FASTA files\n"
              << "  --quals-json FILE     Output quality strings JSON file\n"
              << "  --out-singletons FILE Output singletons FASTQ (gzipped)\n"
              << "  -h, --help            Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string clusters, reads, fastas_dir, quals_json, singletons;

    static struct option long_options[] = {
        {"clusters",       required_argument, nullptr, 'c'},
        {"reads",          required_argument, nullptr, 'r'},
        {"fastas-dir",     required_argument, nullptr, 'f'},
        {"quals-json",     required_argument, nullptr, 'q'},
        {"out-singletons", required_argument, nullptr, 's'},
        {"help",           no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "c:r:f:q:s:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'c': clusters = optarg; break;
            case 'r': reads = optarg; break;
            case 'f': fastas_dir = optarg; break;
            case 'q': quals_json = optarg; break;
            case 's': singletons = optarg; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (clusters.empty() || reads.empty() || fastas_dir.empty() ||
        quals_json.empty() || singletons.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::extract_consensus_inputs(clusters, reads, fastas_dir, quals_json, singletons);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
