#pragma once

#include "common/fastq_parser.hpp"
#include <string>
#include <vector>
#include <memory>
#include <algorithm>
#include <random>
#include <iostream>
#include <filesystem>

namespace dedup {

// Shuffle and split reads into sub-bins of at most max_bin_size.
// Each read is placed into `overlap` consecutive bins (round-robin).
// Returns the list of sub-bin IDs written to out_dir.
inline std::vector<std::string> shuffle_split_parent(
    const std::vector<Read>& reads,
    const std::string& parent_id,
    const std::string& out_dir,
    size_t max_bin_size,
    unsigned seed,
    size_t overlap
) {
    namespace fs = std::filesystem;
    std::vector<std::string> sub_bin_ids;
    size_t count = reads.size();

    fs::create_directories(out_dir);

    if (count <= max_bin_size) {
        // No split needed — write single sub-bin
        std::string sub_id = parent_id + "_ms0";
        std::string out_path = out_dir + "/" + sub_id + ".fastq";
        FastqWriter writer(out_path, false);
        for (const auto& read : reads) {
            writer.write(read);
        }
        writer.flush();
        sub_bin_ids.push_back(sub_id);

        std::cout << "    " << parent_id << ": " << count
                  << " reps (no split needed) -> " << sub_id << "\n";
    } else {
        // Shuffle and split via overlapping round-robin
        size_t num_splits = (count + max_bin_size - 1) / max_bin_size;
        num_splits = std::max(num_splits, overlap);  // need at least `overlap` bins

        // Need a mutable copy for shuffling
        std::vector<Read> shuffled(reads.begin(), reads.end());
        std::mt19937 rng(seed);
        std::shuffle(shuffled.begin(), shuffled.end(), rng);

        std::vector<std::unique_ptr<FastqWriter>> writers;
        for (size_t s = 0; s < num_splits; ++s) {
            std::string sub_id = parent_id + "_ms" + std::to_string(s);
            sub_bin_ids.push_back(sub_id);
            std::string out_path = out_dir + "/" + sub_id + ".fastq";
            writers.push_back(std::make_unique<FastqWriter>(out_path, false));
        }

        // Each read goes to `overlap` consecutive bins
        for (size_t i = 0; i < shuffled.size(); ++i) {
            for (size_t k = 0; k < overlap; ++k) {
                size_t target = (i + k) % num_splits;
                writers[target]->write(shuffled[i]);
            }
        }
        for (auto& w : writers) {
            w->flush();
        }

        std::cout << "    " << parent_id << ": " << count
                  << " reps -> split into " << num_splits << " merge sub-bins\n";
    }

    return sub_bin_ids;
}

}  // namespace dedup
