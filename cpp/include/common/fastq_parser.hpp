#pragma once

#include "common/types.hpp"
#include "common/gzip_stream.hpp"
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <memory>

namespace dedup {

// ============================================================================
// FASTQ Parser - supports both gzipped and plain text
// ============================================================================

class FastqParser {
public:
    explicit FastqParser(const std::string& filepath);
    ~FastqParser() = default;

    // Read next record, returns false when done
    bool next(Read& read);

    // Stream all reads through callback (memory efficient)

    // Load all reads into vector (for small files)
    std::vector<Read> load_all();

    // Load reads into map by ID
    std::unordered_map<std::string, Read> load_map();

private:
    std::string filepath_;
    bool is_gzipped_;
    std::unique_ptr<GzipInputStream> gz_input_;
    std::unique_ptr<std::ifstream> plain_input_;

    bool getline(std::string& line);
};

// ============================================================================
// FASTQ Writer - supports both gzipped and plain text
// ============================================================================

class FastqWriter {
public:
    FastqWriter(const std::string& filepath, bool gzip = true);
    ~FastqWriter() = default;

    void write(const Read& read);
    void flush();

private:
    std::string filepath_;
    bool is_gzipped_;
    std::unique_ptr<GzipOutputStream> gz_output_;
    std::unique_ptr<std::ofstream> plain_output_;
};

// ============================================================================
// FASTA Parser - simple sequence format
// ============================================================================

class FastaParser {
public:
    explicit FastaParser(const std::string& filepath);
    ~FastaParser() = default;

    // Read next record, returns false when done
    bool next(std::string& id, std::string& sequence);

    // Load all sequences into map (id -> sequence)
    std::unordered_map<std::string, std::string> load_map();

    // Load all sequences into vector of pairs
    std::vector<std::pair<std::string, std::string>> load_all();

private:
    std::string filepath_;
    bool is_gzipped_;
    std::unique_ptr<GzipInputStream> gz_input_;
    std::unique_ptr<std::ifstream> plain_input_;
    std::string pending_id_;
    bool has_pending_;

    bool getline(std::string& line);
};

// ============================================================================
// Utility functions
// ============================================================================

// Extract read ID from FASTQ header line (strips @ and everything after first space)
std::string extract_read_id(const std::string& header_line);

// Load barcodes from FASTA file (returns sequences only)
std::vector<std::string> load_barcodes(const std::string& filepath);

}  // namespace dedup
