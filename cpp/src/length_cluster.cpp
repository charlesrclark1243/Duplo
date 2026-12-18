#include "length_cluster.hpp"
#include "common/fastq_parser.hpp"
#include "common/json_utils.hpp"
#include <iostream>
#include <fstream>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <getopt.h>

namespace fs = std::filesystem;

namespace dedup {

std::unordered_map<std::string, std::vector<ReadMetadata>>
cluster_by_length(
    const std::vector<ReadMetadata>& reads,
    double tolerance,
    size_t min_size,
    LengthClusterStats& stats
) {
    std::unordered_map<std::string, std::vector<ReadMetadata>> bins;

    if (reads.empty()) {
        return bins;
    }

    stats.total_reads = reads.size();

    // Single read - create single bin
    if (reads.size() == 1) {
        bins["non_hq_len0"] = reads;
        stats.total_bins = 1;
        stats.singleton_bins = 1;
        return bins;
    }

    // Sort by length
    std::vector<ReadMetadata> sorted_reads = reads;
    std::sort(sorted_reads.begin(), sorted_reads.end(),
              [](const ReadMetadata& a, const ReadMetadata& b) {
                  return a.read_length < b.read_length;
              });

    // Cluster by length tolerance
    std::vector<std::vector<ReadMetadata>> clusters;
    std::vector<ReadMetadata> current_cluster;
    std::vector<ReadMetadata> discarded_reads;
    current_cluster.push_back(sorted_reads[0]);

    for (size_t i = 1; i < sorted_reads.size(); ++i) {
        size_t curr_length = sorted_reads[i].read_length;

        // Calculate mean length of current cluster
        double cluster_sum = 0.0;
        for (const auto& m : current_cluster) {
            cluster_sum += m.read_length;
        }
        double cluster_mean = cluster_sum / current_cluster.size();

        // Handle zero-length reads
        if (cluster_mean == 0) {
            current_cluster.push_back(sorted_reads[i]);
            continue;
        }

        // Calculate relative length difference
        double length_diff = std::abs(static_cast<double>(curr_length) - cluster_mean) / cluster_mean;

        if (length_diff <= tolerance) {
            // Add to current cluster
            current_cluster.push_back(sorted_reads[i]);
        } else {
            // Start new cluster
            if (current_cluster.size() >= min_size) {
                clusters.push_back(std::move(current_cluster));
            } else {
                stats.discarded_reads += current_cluster.size();
                for (auto& r : current_cluster) {
                    discarded_reads.push_back(std::move(r));
                }
            }
            current_cluster.clear();
            current_cluster.push_back(sorted_reads[i]);
        }
    }

    // Handle last cluster
    if (current_cluster.size() >= min_size) {
        clusters.push_back(std::move(current_cluster));
    } else {
        stats.discarded_reads += current_cluster.size();
        for (auto& r : current_cluster) {
            discarded_reads.push_back(std::move(r));
        }
    }

    // Create bin IDs and populate output
    for (size_t i = 0; i < clusters.size(); ++i) {
        std::string bin_id = "non_hq_len" + std::to_string(i);
        bins[bin_id] = std::move(clusters[i]);

        if (bins[bin_id].size() == 1) {
            ++stats.singleton_bins;
        }
    }

    // Collect reads from length groups below min_size into one catch-all bin so they are not
    // lost. That bin is clustered like any other, so its reads become singletons unless they
    // pass the similarity test with another read in it.
    if (!discarded_reads.empty()) {
        bins["non_hq_discarded"] = std::move(discarded_reads);
    }

    stats.total_bins = bins.size();

    return bins;
}

void write_bin_fastqs(
    const std::unordered_map<std::string, std::vector<ReadMetadata>>& bins,
    const std::unordered_map<std::string, Read>& reads_map,
    const std::string& output_dir,
    LengthClusterStats& stats
) {
    // Create output directory
    fs::create_directories(output_dir);

    for (const auto& [bin_id, metadata_list] : bins) {
        // Collect reads for this bin
        std::vector<const Read*> bin_reads;
        for (const auto& meta : metadata_list) {
            auto it = reads_map.find(meta.read_id);
            if (it != reads_map.end()) {
                bin_reads.push_back(&it->second);
            }
        }

        if (bin_reads.empty()) {
            continue;
        }

        // Write FASTQ file
        std::string fastq_path = output_dir + "/" + bin_id + ".fastq";
        std::ofstream out(fastq_path);
        if (!out.is_open()) {
            throw std::runtime_error("Failed to create FASTQ file: " + fastq_path);
        }

        for (const Read* read : bin_reads) {
            out << "@" << read->id << "\n"
                << read->sequence << "\n"
                << "+\n"
                << read->quality << "\n";
        }

        ++stats.fastq_files_written;
    }
}

void write_length_cluster_log(
    const LengthClusterStats& stats,
    const std::string& log_path
) {
    std::ofstream log(log_path);
    if (!log.is_open()) {
        throw std::runtime_error("Failed to open log file: " + log_path);
    }

    auto now = std::chrono::system_clock::now();
    std::time_t now_time = std::chrono::system_clock::to_time_t(now);
    char date_buf[64];
    std::strftime(date_buf, sizeof(date_buf), "%Y-%m-%d", std::localtime(&now_time));

    log << "Length Clustering Log - " << date_buf << "\n";
    log << "============================================================\n\n";

    log << "Coordinate Window Summary:\n";
    log << "  Total coordinate windows: 1\n";
    log << "  Singleton windows: 0\n";
    log << "  Non-singleton windows processed: 1\n\n";

    log << "Length Bin Summary:\n";
    log << "  Total length bins: " << stats.total_bins << "\n";
    log << "  Singleton bins: " << stats.singleton_bins << "\n";
    log << "  Non-singleton bins: " << (stats.total_bins - stats.singleton_bins) << "\n";
    log << "  Total reads: " << stats.total_reads << "\n";
    log << "  Discarded reads: " << stats.discarded_reads << "\n\n";

    log << "FASTQ Output:\n";
    log << "  FASTQ files written: " << stats.fastq_files_written << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --windows-json FILE   Input metadata JSON file\n"
              << "  --reads FILE          Input reads FASTQ file\n"
              << "  --outfile FILE        Output bins JSON file\n"
              << "  --outdir DIR          Output directory for bin FASTQs\n"
              << "  --logfile FILE        Output log file\n"
              << "  --tol FLOAT           Max length difference from the bin's mean, as a fraction\n"
              << "                        of that mean (default: 0.01; the workflow passes 0.05)\n"
              << "  --min-size INT        Minimum cluster size\n"
              << "  -h, --help            Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string windows_json, reads_fastq, outfile, outdir, logfile;
    double tolerance = 0.01;
    size_t min_size = 2;

    static struct option long_options[] = {
        {"windows-json", required_argument, nullptr, 'w'},
        {"reads",        required_argument, nullptr, 'r'},
        {"outfile",      required_argument, nullptr, 'o'},
        {"outdir",       required_argument, nullptr, 'd'},
        {"logfile",      required_argument, nullptr, 'l'},
        {"tol",          required_argument, nullptr, 't'},
        {"min-size",     required_argument, nullptr, 'm'},
        {"help",         no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "w:r:o:d:l:t:m:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'w': windows_json = optarg; break;
            case 'r': reads_fastq = optarg; break;
            case 'o': outfile = optarg; break;
            case 'd': outdir = optarg; break;
            case 'l': logfile = optarg; break;
            case 't': tolerance = std::stod(optarg); break;
            case 'm': min_size = std::stoul(optarg); break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (windows_json.empty() || reads_fastq.empty() || outfile.empty() ||
        outdir.empty() || logfile.empty()) {
        std::cerr << "Error: Required options missing\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        std::cout << "Loading metadata from " << windows_json << "...\n";
        auto metadata = dedup::load_metadata_list(windows_json);
        std::cout << "Loaded " << metadata.size() << " reads\n";

        std::cout << "Clustering by length (tolerance: " << tolerance
                  << ", min_size: " << min_size << ")...\n";

        dedup::LengthClusterStats stats;
        auto bins = dedup::cluster_by_length(metadata, tolerance, min_size, stats);

        std::cout << "Writing bins JSON to " << outfile << "...\n";
        dedup::save_length_bins(bins, outfile);

        std::cout << "Loading reads from " << reads_fastq << "...\n";
        dedup::FastqParser parser(reads_fastq);
        auto reads_map = parser.load_map();

        std::cout << "Writing bin FASTQ files to " << outdir << "...\n";
        dedup::write_bin_fastqs(bins, reads_map, outdir, stats);

        std::cout << "Writing log to " << logfile << "...\n";
        dedup::write_length_cluster_log(stats, logfile);

        std::cout << "Length clustering complete!\n";
        std::cout << "  Total bins: " << stats.total_bins << "\n";
        std::cout << "  FASTQ files: " << stats.fastq_files_written << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
