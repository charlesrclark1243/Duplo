#pragma once

#include "common/types.hpp"
#include <string>
#include <vector>
#include <regex>

namespace dedup {

// Barcode match information
struct BarcodeMatch {
    size_t start;
    size_t end;
    enum Location { HEAD, TAIL, NEITHER };
    Location location;
};

// Read trimmer with barcode detection and splitting
class ReadTrimmer {
public:
    ReadTrimmer(const std::vector<std::string>& barcodes, int crop_length);

    // Process a single read
    // May produce zero or more output reads (splits recursively at interior barcodes)
    // Returns empty vector if read is too short after trimming
    std::vector<Read> process(const Read& read);

    // Get trimming statistics
    struct Stats {
        size_t reads_processed = 0;
        size_t reads_output = 0;
        size_t reads_split = 0;
        size_t reads_too_short = 0;
    };

    const Stats& stats() const { return stats_; }

private:
    std::vector<std::string> barcodes_;
    int crop_length_;
    Stats stats_;

    static constexpr int MIN_TRIMMED_LENGTH = 50;
    static constexpr int BARCODE_MARGIN = 13;

    // Find all barcode matches in sequence
    std::vector<BarcodeMatch> find_barcodes(const std::string& sequence) const;

    // Classify match location based on position
    BarcodeMatch::Location classify_match(size_t start, size_t seq_len) const;

    // Check if sequence is long enough after trimming
    bool long_enough(size_t seq_len, int head_crop, int tail_crop) const;

    // Bin matches by location
    struct BinnedMatches {
        std::vector<BarcodeMatch> head;
        std::vector<BarcodeMatch> tail;
        std::vector<BarcodeMatch> neither;
    };
    BinnedMatches bin_matches(const std::vector<BarcodeMatch>& matches) const;

    // Process read recursively (for splitting)
    void process_internal(const Read& read, std::vector<Read>& output);

    // Trim and output a read
    void trim_read(const Read& read, int head_crop, int tail_crop, std::vector<Read>& output);
};

// Write trimming log
void write_trim_log(
    const ReadTrimmer::Stats& stats,
    int crop_length,
    const std::string& log_path
);

}  // namespace dedup
