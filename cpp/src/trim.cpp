#include "trim.hpp"
#include "common/fastq_parser.hpp"
#include <iostream>
#include <fstream>
#include <chrono>
#include <ctime>
#include <algorithm>
#include <getopt.h>

namespace dedup {

ReadTrimmer::ReadTrimmer(const std::vector<std::string>& barcodes, int crop_length)
    : barcodes_(barcodes), crop_length_(crop_length) {}

std::vector<BarcodeMatch> ReadTrimmer::find_barcodes(const std::string& sequence) const {
    std::vector<BarcodeMatch> matches;

    for (const auto& barcode : barcodes_) {
        size_t pos = 0;
        while ((pos = sequence.find(barcode, pos)) != std::string::npos) {
            BarcodeMatch match;
            match.start = pos;
            match.end = pos + barcode.size();
            match.location = classify_match(match.start, sequence.size());
            matches.push_back(match);
            pos += barcode.size();  // Non-overlapping matches (matches Python re.finditer)
        }
    }

    return matches;
}

BarcodeMatch::Location ReadTrimmer::classify_match(size_t start, size_t seq_len) const {
    // Head: within 50 bases of start
    if (start <= 50) {
        return BarcodeMatch::HEAD;
    }
    // Tail: within 50 bases of end
    if (start >= 50 && start >= seq_len - 50) {
        return BarcodeMatch::TAIL;
    }
    // Neither: interior match
    return BarcodeMatch::NEITHER;
}

bool ReadTrimmer::long_enough(size_t seq_len, int head_crop, int tail_crop) const {
    // tail_crop is negative, so we add it
    // Check if: seq_len >= head_crop + abs(tail_crop) + MIN_TRIMMED_LENGTH
    return static_cast<int>(seq_len) >= (head_crop - tail_crop + MIN_TRIMMED_LENGTH);
}

ReadTrimmer::BinnedMatches ReadTrimmer::bin_matches(
    const std::vector<BarcodeMatch>& matches) const {
    BinnedMatches binned;

    for (const auto& match : matches) {
        switch (match.location) {
            case BarcodeMatch::HEAD:
                binned.head.push_back(match);
                break;
            case BarcodeMatch::TAIL:
                binned.tail.push_back(match);
                break;
            case BarcodeMatch::NEITHER:
                binned.neither.push_back(match);
                break;
        }
    }

    // Sort by position
    auto sort_by_start = [](const BarcodeMatch& a, const BarcodeMatch& b) {
        return a.start < b.start;
    };
    std::sort(binned.head.begin(), binned.head.end(), sort_by_start);
    std::sort(binned.tail.begin(), binned.tail.end(), sort_by_start);
    std::sort(binned.neither.begin(), binned.neither.end(), sort_by_start);

    return binned;
}

void ReadTrimmer::trim_read(const Read& read, int head_crop, int tail_crop,
                            std::vector<Read>& output) {
    // tail_crop is negative
    size_t start = static_cast<size_t>(head_crop);
    size_t end = read.sequence.size() + tail_crop;  // tail_crop is negative

    if (end <= start) {
        ++stats_.reads_too_short;
        return;
    }

    Read trimmed;
    trimmed.id = read.id;
    trimmed.sequence = read.sequence.substr(start, end - start);
    trimmed.quality = read.quality.substr(start, end - start);

    output.push_back(std::move(trimmed));
    ++stats_.reads_output;
}

void ReadTrimmer::process_internal(const Read& read, std::vector<Read>& output) {
    int head_crop = crop_length_;
    int tail_crop = -crop_length_;  // Negative for tail cropping

    auto matches = find_barcodes(read.sequence);
    auto binned = bin_matches(matches);

    // Check for interior barcode (neither head nor tail)
    if (!binned.neither.empty()) {
        // Split read at first interior barcode
        const auto& split_point = binned.neither[0];
        ++stats_.reads_split;

        // Create two sub-reads
        Read read_a;
        read_a.id = read.id + "_A";
        read_a.sequence = read.sequence.substr(0, split_point.start);
        read_a.quality = read.quality.substr(0, split_point.start);

        Read read_b;
        read_b.id = read.id + "_B";
        read_b.sequence = read.sequence.substr(split_point.start);
        read_b.quality = read.quality.substr(split_point.start);

        // Recursively process both parts
        process_internal(read_a, output);
        process_internal(read_b, output);
        return;
    }

    // No interior barcode - adjust crop based on head/tail matches
    if (!binned.head.empty()) {
        // Use last head match end + margin
        head_crop = static_cast<int>(binned.head.back().end) + BARCODE_MARGIN;
    }
    if (!binned.tail.empty()) {
        // Use first tail match start - margin - sequence length (negative)
        tail_crop = static_cast<int>(binned.tail.front().start) - BARCODE_MARGIN
                    - static_cast<int>(read.sequence.size());
    }

    // Check if read is long enough after trimming
    if (!long_enough(read.sequence.size(), head_crop, tail_crop)) {
        ++stats_.reads_too_short;
        return;
    }

    // Trim and output
    trim_read(read, head_crop, tail_crop, output);
}

std::vector<Read> ReadTrimmer::process(const Read& read) {
    std::vector<Read> output;
    ++stats_.reads_processed;
    process_internal(read, output);
    return output;
}

void write_trim_log(
    const ReadTrimmer::Stats& stats,
    int crop_length,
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

    log << date_buf << "\n\n";
    log << "Base crop length is " << crop_length << " bases from head and tail of all reads\n";
    log << "Some reads may have this value adjusted, this will be listed per read\n\n";
    log << "Statistics:\n";
    log << "  Reads processed: " << stats.reads_processed << "\n";
    log << "  Reads output: " << stats.reads_output << "\n";
    log << "  Reads split: " << stats.reads_split << "\n";
    log << "  Reads too short: " << stats.reads_too_short << "\n";
}

}  // namespace dedup

// ============================================================================
// Main
// ============================================================================

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "Options:\n"
              << "  --infile FILE     Input FASTQ file\n"
              << "  --outfile FILE    Output FASTQ file (gzipped)\n"
              << "  --barcodes FILE   Barcodes FASTA file\n"
              << "  --crop INT        Crop length from head and tail\n"
              << "  --logfile FILE    Output log file\n"
              << "  -h, --help        Show this help\n";
}

int main(int argc, char* argv[]) {
    std::string infile, outfile, barcodes_file, logfile;
    int crop = -1;  // Unspecified; zero explicitly disables the fixed end crop.

    static struct option long_options[] = {
        {"infile",   required_argument, nullptr, 'i'},
        {"outfile",  required_argument, nullptr, 'o'},
        {"barcodes", required_argument, nullptr, 'b'},
        {"crop",     required_argument, nullptr, 'c'},
        {"logfile",  required_argument, nullptr, 'l'},
        {"help",     no_argument,       nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "i:o:b:c:l:h", long_options, nullptr)) != -1) {
        switch (opt) {
            case 'i': infile = optarg; break;
            case 'o': outfile = optarg; break;
            case 'b': barcodes_file = optarg; break;
            case 'c': crop = std::stoi(optarg); break;
            case 'l': logfile = optarg; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (infile.empty() || outfile.empty() || barcodes_file.empty() ||
        crop < 0 || logfile.empty()) {
        std::cerr << "Error: All options are required\n";
        print_usage(argv[0]);
        return 1;
    }

    try {
        // Load barcodes
        auto barcodes = dedup::load_barcodes(barcodes_file);
        std::cout << "Loaded " << barcodes.size() << " barcodes\n";

        // Create trimmer
        dedup::ReadTrimmer trimmer(barcodes, crop);

        // Open input and output
        dedup::FastqParser parser(infile);
        dedup::FastqWriter writer(outfile, true);

        // Process reads
        dedup::Read read;
        while (parser.next(read)) {
            auto trimmed_reads = trimmer.process(read);
            for (const auto& trimmed : trimmed_reads) {
                writer.write(trimmed);
            }
        }

        // Write log
        dedup::write_trim_log(trimmer.stats(), crop, logfile);

        std::cout << "Trimming complete:\n";
        std::cout << "  Processed: " << trimmer.stats().reads_processed << "\n";
        std::cout << "  Output: " << trimmer.stats().reads_output << "\n";
        std::cout << "  Split: " << trimmer.stats().reads_split << "\n";
        std::cout << "  Too short: " << trimmer.stats().reads_too_short << "\n";

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
