#include "build_consensus.hpp"
#include "common/fastq_parser.hpp"
#include "common/json_utils.hpp"
#include <iostream>
#include <algorithm>
#include <cmath>
#include <getopt.h>
#include <dirent.h>
#include <fstream>
#include <unordered_set>
#include <vector>

namespace dedup {

Read build_direct_consensus(
    const std::string& consensus_seq,
    const std::string& rep_id,
    size_t cluster_size,
    const JsonValue& cluster_quals
) {
    // Compute mean Phred across all bases of all reads in the cluster
    double phred_sum = 0.0;
    int phred_count = 0;
    for (const auto& [read_id, qual_val] : cluster_quals.as_object()) {
        const std::string& qual = qual_val.as_string();
        for (char c : qual) {
            phred_sum += static_cast<double>(c) - 33.0;
            ++phred_count;
        }
    }
    double mean_phred = phred_count > 0 ? phred_sum / phred_count : 20.0;
    double capped = std::min(40.0, mean_phred);
    char qual_char = static_cast<char>(
        std::max(0, std::min(40, static_cast<int>(std::round(capped)))) + 33);

    Read result;
    result.id = rep_id + "_cons" + std::to_string(cluster_size);
    result.sequence = consensus_seq;
    result.quality = std::string(consensus_seq.size(), qual_char);
    return result;
}

// Load sequences from a spoa FASTA output file (.aln)
static std::vector<std::pair<std::string, std::string>> load_alignment(const std::string& path) {
    std::vector<std::pair<std::string, std::string>> seqs;
    std::ifstream in(path);
    if (!in.is_open()) return seqs;

    std::string line, current_id, current_seq;

    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;

        if (line[0] == '>') {
            if (!current_id.empty() && !current_seq.empty()) {
                seqs.emplace_back(std::move(current_id), std::move(current_seq));
            }
            current_id = line.substr(1);
            auto sp = current_id.find(' ');
            if (sp != std::string::npos) current_id = current_id.substr(0, sp);
            current_seq.clear();
        } else {
            current_seq += line;
        }
    }

    if (!current_id.empty() && !current_seq.empty()) {
        seqs.emplace_back(std::move(current_id), std::move(current_seq));
    }

    return seqs;
}

// List .aln files in a directory
static std::vector<std::string> list_aln_files(const std::string& dir) {
    std::vector<std::string> files;
    DIR* d = opendir(dir.c_str());
    if (!d) return files;

    struct dirent* entry;
    while ((entry = readdir(d)) != nullptr) {
        std::string name = entry->d_name;
        if (name.size() > 4 && name.substr(name.size() - 4) == ".aln") {
            files.push_back(dir + "/" + name);
        }
    }
    closedir(d);
    std::sort(files.begin(), files.end());
    return files;
}

void build_consensus_fastq(
    const std::string& clusters_path,
    const std::string& reads_path,
    const std::string& alns_dir,
    const std::string& quals_json_path,
    const std::string& singletons_path,
    const std::string& out_reads_path,
    const std::string& out_dupes_path
) {
    // Load clusters
    auto clusters = load_clusters(clusters_path);
    std::cout << "Loaded " << clusters.size() << " clusters\n";

    // Load quality JSON
    auto quals_json = load_json(quals_json_path);
    std::cout << "Loaded quality data\n";

    // Identify multi-member cluster IDs and their representatives
    std::unordered_map<std::string, std::string> cluster_rep;  // cluster_id -> rep_id
    std::unordered_map<std::string, size_t> cluster_sizes;
    std::unordered_set<std::string> duplicate_ids;

    for (const auto& [cluster_id, read_ids] : clusters) {
        if (cluster_id == "-1" || read_ids.size() < 2) continue;

        cluster_rep[cluster_id] = read_ids[0];  // representative at index 0: names the consensus
        cluster_sizes[cluster_id] = read_ids.size();

        // Every member is replaced by the consensus, which is built from all of them, so every member
        // (the representative included) goes to the duplicates FASTQ. Exception below: a group whose
        // consensus failed keeps its representative as itself in the output, so that read is removed
        // from this set again.
        for (size_t i = 0; i < read_ids.size(); ++i) {
            duplicate_ids.insert(read_ids[i]);
        }
    }

    std::cout << "Multi-member clusters: " << cluster_rep.size() << "\n";
    std::cout << "Duplicate reads: " << duplicate_ids.size() << "\n";

    // Open output writers
    FastqWriter out_writer(out_reads_path, true);
    FastqWriter dupes_writer(out_dupes_path, true);

    // Process each .aln file — extract spoa's consensus sequence
    auto aln_files = list_aln_files(alns_dir);
    std::cout << "Found " << aln_files.size() << " alignment files\n";

    // Track which clusters successfully produced a consensus
    std::unordered_set<std::string> processed_clusters;

    size_t consensus_count = 0;
    size_t fallback_count = 0;
    for (const auto& aln_path : aln_files) {
        // Extract cluster ID from filename (e.g., "42.aln" -> "42")
        std::string filename = aln_path.substr(aln_path.rfind('/') + 1);
        std::string cluster_id = filename.substr(0, filename.size() - 4);  // remove .aln

        auto rep_it = cluster_rep.find(cluster_id);
        if (rep_it == cluster_rep.end()) {
            std::cerr << "Warning: alignment " << cluster_id << " has no matching cluster\n";
            continue;
        }

        // Load records from .aln file
        auto seqs = load_alignment(aln_path);
        if (seqs.empty()) {
            std::cerr << "Warning: empty alignment for cluster " << cluster_id << "\n";
            continue;
        }

        // First record is spoa's consensus (named "Consensus" in both -r 0 and -r 2)
        std::string consensus_seq;
        if (seqs[0].first == "Consensus") {
            consensus_seq = seqs[0].second;
        } else {
            // Unexpected format — use first record anyway
            std::cerr << "Warning: first record in " << cluster_id
                      << ".aln is not 'Consensus' (got '" << seqs[0].first << "')\n";
            consensus_seq = seqs[0].second;
        }

        if (consensus_seq.empty()) {
            std::cerr << "Warning: empty consensus for cluster " << cluster_id << "\n";
            continue;
        }

        // Build consensus read with flat quality from cluster's mean Phred
        const auto& cluster_quals = quals_json[cluster_id];
        Read consensus = build_direct_consensus(
            consensus_seq, rep_it->second, cluster_sizes[cluster_id], cluster_quals
        );

        out_writer.write(consensus);
        ++consensus_count;
        processed_clusters.insert(cluster_id);
    }

    // Fallback: for any multi-member cluster that didn't produce a consensus
    // (empty consensus or missing alignment), emit the original representative
    // read so it isn't silently lost from the output.
    std::unordered_set<std::string> fallback_rep_ids;
    for (const auto& [cluster_id, rep_id] : cluster_rep) {
        if (processed_clusters.find(cluster_id) == processed_clusters.end()) {
            fallback_rep_ids.insert(rep_id);
        }
    }

    // A representative written as itself is kept, not replaced: it is not a duplicate.
    for (const auto& rep_id : fallback_rep_ids) {
        duplicate_ids.erase(rep_id);
    }

    if (!fallback_rep_ids.empty()) {
        std::cerr << "Warning: " << fallback_rep_ids.size()
                  << " clusters need representative fallback\n";
        FastqParser fallback_parser(reads_path);
        Read read;
        while (fallback_parser.next(read)) {
            if (fallback_rep_ids.count(read.id)) {
                out_writer.write(read);
                ++fallback_count;
                if (fallback_count == fallback_rep_ids.size()) break;
            }
        }
    }

    std::cout << "Built " << consensus_count << " consensus sequences\n";
    if (fallback_count > 0) {
        std::cout << "Fallback to representative for " << fallback_count << " clusters\n";
    }

    // Append singletons to output
    size_t singleton_count = 0;
    {
        FastqParser singleton_parser(singletons_path);
        Read read;
        while (singleton_parser.next(read)) {
            out_writer.write(read);
            ++singleton_count;
        }
    }
    std::cout << "Appended " << singleton_count << " singleton reads\n";

    // Write duplicate reads from original FASTQ
    size_t dupe_count = 0;
    {
        FastqParser orig_parser(reads_path);
        Read read;
        while (orig_parser.next(read)) {
            if (duplicate_ids.count(read.id)) {
                dupes_writer.write(read);
                ++dupe_count;
            }
        }
    }
    std::cout << "Wrote " << dupe_count << " duplicate reads\n";

    out_writer.flush();
    dupes_writer.flush();

    std::cout << "Output reads: " << (consensus_count + fallback_count + singleton_count)
              << " (" << consensus_count << " consensus + " << fallback_count
              << " fallback + " << singleton_count << " singletons)\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --clusters FILE       Clusters JSON file\n"
              << "  --reads FILE          Original trimmed FASTQ file (gzipped)\n"
              << "  --alns-dir DIR        Directory with spoa alignment files (.aln)\n"
              << "  --quals-json FILE     Quality strings JSON file\n"
              << "  --singletons FILE     Singletons FASTQ file (gzipped)\n"
              << "  --out-reads FILE      Output consensus + singletons FASTQ (gzipped)\n"
              << "  --out-dupes FILE      Output duplicate reads FASTQ (gzipped)\n"
              << "  -h, --help            Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string clusters, reads, alns_dir, quals_json, singletons, out_reads, out_dupes;

    static struct option long_options[] = {
        {"clusters",    required_argument, nullptr, 'c'},
        {"reads",       required_argument, nullptr, 'r'},
        {"alns-dir",    required_argument, nullptr, 'a'},
        {"quals-json",  required_argument, nullptr, 'q'},
        {"singletons",  required_argument, nullptr, 's'},
        {"out-reads",   required_argument, nullptr, 'o'},
        {"out-dupes",   required_argument, nullptr, 'd'},
        {"help",        no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "c:r:a:q:s:o:d:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'c': clusters = optarg; break;
            case 'r': reads = optarg; break;
            case 'a': alns_dir = optarg; break;
            case 'q': quals_json = optarg; break;
            case 's': singletons = optarg; break;
            case 'o': out_reads = optarg; break;
            case 'd': out_dupes = optarg; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (clusters.empty() || reads.empty() || alns_dir.empty() ||
        quals_json.empty() || singletons.empty() ||
        out_reads.empty() || out_dupes.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        dedup::build_consensus_fastq(
            clusters, reads, alns_dir, quals_json, singletons, out_reads, out_dupes
        );
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
