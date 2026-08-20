#include "extract_metadata.hpp"
#include "common/fastq_parser.hpp"
#include "common/json_utils.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <chrono>
#include <ctime>
#include <getopt.h>

namespace dedup {

std::vector<ReadMetadata> extract_metadata(const std::string& fastq_path) {
    std::vector<ReadMetadata> metadata;
    FastqParser parser(fastq_path);

    Read read;
    while (parser.next(read)) {
        metadata.push_back({read.id, read.length()});
    }

    return metadata;
}

void write_metadata_log(
    const std::vector<ReadMetadata>& metadata,
    const std::string& log_path
) {
    std::ofstream log(log_path);
    if (!log.is_open()) {
        throw std::runtime_error("Failed to open log file: " + log_path);
    }

    // Get current date
    auto now = std::chrono::system_clock::now();
    std::time_t now_time = std::chrono::system_clock::to_time_t(now);
    char date_buf[64];
    std::strftime(date_buf, sizeof(date_buf), "%Y-%m-%d", std::localtime(&now_time));

    log << "Extract Read Metadata Log - " << date_buf << "\n";
    log << "============================================================\n\n";
    log << "Total reads: " << metadata.size() << "\n";

    if (!metadata.empty()) {
        std::vector<size_t> lengths;
        lengths.reserve(metadata.size());
        for (const auto& m : metadata) {
            lengths.push_back(m.read_length);
        }

        size_t min_len = *std::min_element(lengths.begin(), lengths.end());
        size_t max_len = *std::max_element(lengths.begin(), lengths.end());
        double mean_len = std::accumulate(lengths.begin(), lengths.end(), 0.0) / lengths.size();

        log << "Min read length: " << min_len << "\n";
        log << "Max read length: " << max_len << "\n";
        log << "Mean read length: " << std::fixed << std::setprecision(1) << mean_len << "\n";
    }
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --infile FILE     Input FASTQ file (gzipped or plain)\n"
              << "  --outfile FILE    Output JSON file\n"
              << "  --logfile FILE    Output log file\n"
              << "  -h, --help        Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string infile, outfile, logfile;

    static struct option long_options[] = {
        {"infile",  required_argument, nullptr, 'i'},
        {"outfile", required_argument, nullptr, 'o'},
        {"logfile", required_argument, nullptr, 'l'},
        {"help",    no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "i:o:l:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'i': infile = optarg; break;
            case 'o': outfile = optarg; break;
            case 'l': logfile = optarg; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (infile.empty() || outfile.empty() || logfile.empty()) {
        std::cerr << "Error: --infile, --outfile, and --logfile are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        std::cout << "Extracting read metadata from " << infile << "...\n";

        auto metadata = dedup::extract_metadata(infile);

        std::cout << "Writing metadata JSON to " << outfile << "...\n";
        dedup::save_metadata_list(metadata, outfile);

        std::cout << "Writing log to " << logfile << "...\n";
        dedup::write_metadata_log(metadata, logfile);

        std::cout << "Extracted metadata for " << metadata.size() << " reads\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
