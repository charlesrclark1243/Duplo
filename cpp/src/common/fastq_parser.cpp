#include "common/fastq_parser.hpp"
#include <stdexcept>
#include <algorithm>

namespace dedup {

// ============================================================================
// FastqParser
// ============================================================================

FastqParser::FastqParser(const std::string& filepath)
    : filepath_(filepath), is_gzipped_(is_gzipped(filepath)) {
    if (is_gzipped_) {
        gz_input_ = std::make_unique<GzipInputStream>(filepath);
    } else {
        plain_input_ = std::make_unique<std::ifstream>(filepath);
        if (!plain_input_->is_open()) {
            throw std::runtime_error("Failed to open FASTQ file: " + filepath);
        }
    }
}

bool FastqParser::getline(std::string& line) {
    if (is_gzipped_) {
        return gz_input_->getline(line);
    } else {
        if (std::getline(*plain_input_, line)) {
            // Remove carriage return if present (Windows line endings)
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            return true;
        }
        return false;
    }
}

bool FastqParser::next(Read& read) {
    std::string line;

    // Line 1: Header (starts with @)
    if (!getline(line)) return false;
    if (line.empty() || line[0] != '@') {
        throw std::runtime_error("Invalid FASTQ: expected header starting with @");
    }
    read.id = extract_read_id(line);

    // Line 2: Sequence
    if (!getline(read.sequence)) {
        throw std::runtime_error("Invalid FASTQ: unexpected EOF after header");
    }

    // Line 3: Plus line (starts with +)
    if (!getline(line)) {
        throw std::runtime_error("Invalid FASTQ: unexpected EOF after sequence");
    }
    if (line.empty() || line[0] != '+') {
        throw std::runtime_error("Invalid FASTQ: expected + line");
    }

    // Line 4: Quality
    if (!getline(read.quality)) {
        throw std::runtime_error("Invalid FASTQ: unexpected EOF after + line");
    }

    return true;
}

std::vector<Read> FastqParser::load_all() {
    std::vector<Read> reads;
    Read read;
    while (next(read)) {
        reads.push_back(std::move(read));
    }
    return reads;
}

std::unordered_map<std::string, Read> FastqParser::load_map() {
    std::unordered_map<std::string, Read> reads;
    Read read;
    while (next(read)) {
        reads[read.id] = std::move(read);
    }
    return reads;
}

// ============================================================================
// FastqWriter
// ============================================================================

FastqWriter::FastqWriter(const std::string& filepath, bool gzip)
    : filepath_(filepath), is_gzipped_(gzip) {
    if (is_gzipped_) {
        gz_output_ = std::make_unique<GzipOutputStream>(filepath);
    } else {
        plain_output_ = std::make_unique<std::ofstream>(filepath);
        if (!plain_output_->is_open()) {
            throw std::runtime_error("Failed to open FASTQ file for writing: " + filepath);
        }
    }
}

void FastqWriter::write(const Read& read) {
    if (is_gzipped_) {
        gz_output_->writeline("@" + read.id);
        gz_output_->writeline(read.sequence);
        gz_output_->writeline("+");
        gz_output_->writeline(read.quality);
    } else {
        *plain_output_ << "@" << read.id << "\n"
                       << read.sequence << "\n"
                       << "+\n"
                       << read.quality << "\n";
    }
}

void FastqWriter::flush() {
    if (is_gzipped_) {
        gz_output_->flush();
    } else {
        plain_output_->flush();
    }
}

// ============================================================================
// FastaParser
// ============================================================================

FastaParser::FastaParser(const std::string& filepath)
    : filepath_(filepath), is_gzipped_(is_gzipped(filepath)), has_pending_(false) {
    if (is_gzipped_) {
        gz_input_ = std::make_unique<GzipInputStream>(filepath);
    } else {
        plain_input_ = std::make_unique<std::ifstream>(filepath);
        if (!plain_input_->is_open()) {
            throw std::runtime_error("Failed to open FASTA file: " + filepath);
        }
    }
}

bool FastaParser::getline(std::string& line) {
    if (is_gzipped_) {
        return gz_input_->getline(line);
    } else {
        if (std::getline(*plain_input_, line)) {
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            return true;
        }
        return false;
    }
}

bool FastaParser::next(std::string& id, std::string& sequence) {
    std::string line;
    sequence.clear();

    // Use pending ID if we have one from previous read
    if (has_pending_) {
        id = std::move(pending_id_);
        has_pending_ = false;
    } else {
        // Find next header
        while (getline(line)) {
            if (!line.empty() && line[0] == '>') {
                id = line.substr(1);
                // Remove everything after first space
                auto space_pos = id.find(' ');
                if (space_pos != std::string::npos) {
                    id = id.substr(0, space_pos);
                }
                break;
            }
        }
        if (id.empty()) return false;
    }

    // Read sequence lines until next header or EOF
    while (getline(line)) {
        if (!line.empty() && line[0] == '>') {
            pending_id_ = line.substr(1);
            auto space_pos = pending_id_.find(' ');
            if (space_pos != std::string::npos) {
                pending_id_ = pending_id_.substr(0, space_pos);
            }
            has_pending_ = true;
            break;
        }
        sequence += line;
    }

    return !sequence.empty();
}

std::unordered_map<std::string, std::string> FastaParser::load_map() {
    std::unordered_map<std::string, std::string> sequences;
    std::string id, sequence;
    while (next(id, sequence)) {
        sequences[id] = std::move(sequence);
    }
    return sequences;
}

std::vector<std::pair<std::string, std::string>> FastaParser::load_all() {
    std::vector<std::pair<std::string, std::string>> sequences;
    std::string id, sequence;
    while (next(id, sequence)) {
        sequences.emplace_back(std::move(id), std::move(sequence));
    }
    return sequences;
}

// ============================================================================
// Utility functions
// ============================================================================

std::string extract_read_id(const std::string& header_line) {
    // Skip @ if present
    size_t start = (header_line[0] == '@') ? 1 : 0;

    // Find first space or end of string
    size_t end = header_line.find(' ', start);
    if (end == std::string::npos) {
        end = header_line.size();
    }

    return header_line.substr(start, end - start);
}

std::vector<std::string> load_barcodes(const std::string& filepath) {
    std::vector<std::string> barcodes;
    FastaParser parser(filepath);
    std::string id, sequence;
    while (parser.next(id, sequence)) {
        barcodes.push_back(std::move(sequence));
    }
    return barcodes;
}

}  // namespace dedup
